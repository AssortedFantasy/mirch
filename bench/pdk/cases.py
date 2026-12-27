"""Stimuli, exact Liberty table points and deck generators for the pinned PDK."""
from dataclasses import dataclass
from itertools import product
from pathlib import Path

from sky130 import CORNERS, MODELS, require


@dataclass(frozen=True)
class Case:
    cell: str
    pin: str = 'A'
    rising: bool = True  # input direction
    stages: int = 1
    ramp_ps: float = 100
    load_ff: float = 10
    corner: str = 'tt'
    vdd: float = 1.8
    temp_c: int = 25
    offset_mv: int = 0
    liberty: dict | None = None

    @property
    def mirror(self):
        return self.cell == 'mirror'

    @property
    def output_rise(self):
        return self.rising != bool(self.stages % 2)

    @property
    def nodes(self):
        return [f'y{i}' for i in range(1, self.stages)] + ['y']

    @property
    def signals(self):
        if self.mirror:
            return {'gate': 'v(g)', 'ref': 'i(vref)', 'copy': 'i(vcopy)'}
        terms = ['v(x)', 'i(vdd)', 'i(vload)'] + [f'v({node})' for node in self.nodes]
        return dict(zip(['input', 'supply', 'load'] + self.nodes, terms))

    @property
    def label(self):
        if self.mirror:
            return f'mirror_{self.corner}_{self.offset_mv}mV'
        return (f'{self.cell}{self.stages}_{self.pin}_{"up" if self.rising else "down"}_'
                f'{self.corner}_{self.temp_c}C_{self.vdd}V_{self.ramp_ps:.9g}ps_{self.load_ff}fF')


def table(pdk, cell, pin, rising, i, j):
    arc = pdk.arc(cell, pin)
    edge = 'fall' if rising else 'rise'
    delay = arc[f'cell_{edge},del_1_7_7']
    slew = arc[f'{edge}_transition,del_1_7_7']
    for axis in ('index_1', 'index_2'):
        require(delay[axis] == slew[axis] and len(delay[axis]) == 7, 'mismatched Liberty axes')
    target = dict(delay=delay['values'][i][j]*1e-9, slew=slew['values'][i][j]*1e-9)
    return Case(cell, pin, rising, ramp_ps=delay['index_1'][i]*1000/.6,
                load_ff=delay['index_2'][j]*1000, liberty=target)


def cases(pdk, suite):
    if suite in ('anchor', 'liberty', 'smoke'):
        grid = [(2, 3)] if suite != 'liberty' else list(product(range(7), repeat=2))
        arcs = [('inv', 'A'), ('nand2', 'A'), ('nand2', 'B')]
        for (cell, pin), rising, (i, j) in product(arcs, [True, False], grid):
            yield table(pdk, cell, pin, rising, i, j)
    if suite in ('mirror', 'smoke'):
        for corner, mv in product(CORNERS, (0, -10, 10, 0)):
            yield Case('mirror', corner=corner, offset_mv=mv)
    if suite == 'chain':
        for rising in (True, False):
            for n, f in ((6, 10), (6, 40), (6, 10), (8, 10), (6, 10)):
                yield Case('inv', rising=rising, stages=n, load_ff=f)
    if suite == 'smoke':
        for corner, temp, vdd in [('ss', 85, 1.7), ('ff', 0, 1.8)]:
            for pin, rising in product('AB', (True, False)):
                yield Case('nand2', pin, rising, corner=corner, vdd=vdd, temp_c=temp)
    if suite == 'nand':
        axes = 'AB', (True, False), CORNERS, (1.7, 1.75, 1.8), (0, 25, 85), range(7), range(7)
        for pin, rising, corner, vdd, temp, ramp, load in product(*axes):
            yield Case('nand2', pin, rising, ramp_ps=10*2**ramp, load_ff=2**load,
                       corner=corner, vdd=vdd, temp_c=temp)


def circuit(pdk, c, raw=False):
    """Keep sense currents positive into the capacitor and into Vdd."""
    if c.mirror:
        lines = ['Iref 0 g 10u', 'Vref g d 0', 'E1 c 0 g 0 1', f'Vcopy b c {c.offset_mv}m']
        for name, drain in [('ref', 'd'), ('copy', 'b')]:
            if raw:
                lines.append(f'X{name} {drain} g 0 0 sky130_fd_pr__{MODELS[0]} w=.65 l=.15')
            else:
                fet, = [m for m in pdk.devices['inv'] if m.tag == 'n']
                # Build the mirror with the conventional D,G,S,B order.
                lines.append(fet.render(dict(zip(fet.pins, [drain, 'g', '0', '0'])), name))
        return lines

    a, b = (0, c.vdd) if c.rising else (c.vdd, 0)
    lines = [f'Vdd pwr 0 {c.vdd}', f'Vin x 0 pwl(0 {a} 1n {a} {1000+c.ramp_ps}p {b} 10n {b})']
    for i, (x, y) in enumerate(zip(['x']+c.nodes, c.nodes)):
        ports = [x] if c.cell == 'inv' else [x, 'pwr'] if c.pin == 'A' else ['pwr', x]
        if raw:
            lines.append(f'X{i} {" ".join(ports)} 0 0 pwr pwr {y} sky130_fd_sc_hd__{c.cell}_1')
        else:
            nodes = dict(A=ports[0], B=ports[-1], Y=y, VGND='0', VNB='0', VPB='pwr', VPWR='pwr')
            nodes['a_113_47#'] = f'n{i}'
            lines += [fet.render(nodes, f'{i}_') for fet in pdk.devices[c.cell]]
    return lines + ['Vload y yy 0', f'Cload yy 0 {c.load_ff}f']


def deck(pdk, c, engine, fine=False, step=10, rtol=1e-4, atol=1e-6):
    """Lower only the cards in use. Keep the wrapper on the raw ngspice path."""
    raw = engine == 'raw'
    cell = None if c.mirror else c.cell
    models = pdk.raw(cell, c.corner) if raw else pdk.library(c.corner, 'n' if c.mirror else 'np')
    lines = circuit(pdk, c, raw) + models
    if engine != 'xyce':
        lines += [f'.temp {c.temp_c}']
    if engine == 'mirch':
        if c.mirror:
            lines += ['.op'] + [f'.measure {k} {v}' for k, v in c.signals.items()]
        else:
            direction = 'rise' if c.output_rise else 'fall'
            lines += [f'.tran to=10n maxstep={step}p rtol={rtol} atol={atol}']
            lines += [f'.measure t{pct} v(y) {direction}=1 level={pct*c.vdd/100}'
                      for pct in (20, 50, 80)]
            lines += ['.measure charge i(Vdd) integral', '.measure qload i(Vload) integral']
            lines += [f'.measure final_{n} v({n}) at=10n' for n in c.nodes]
    elif engine == 'xyce':
        require(not c.mirror, 'Xyce compatibility probe is for the inverter')
        lines = [c.label] + lines + [f'.options device temp={c.temp_c}', '.tran 1p 10n 0 1p',
                                     '.print tran v(x) v(y) i(vdd) i(vload)']
    else:
        refstep = .5 if engine == "ultra" else 2 if fine else 5
        rel = 1e-9 if c.mirror else 1e-7 if engine == "ultra" else 1e-6 if fine else 1e-5
        lines = [c.label] + lines + [f'.option klu reltol={rel} abstol=1e-15 vntol=1e-10 trtol=1',
                                     '.control', 'set numdgt=17', 'set wr_singlescale', 'op']
        if raw:
            lines.append('showmod : all')
        if not c.mirror:
            lines.append(f'tran {refstep}p 10n 0 {refstep}p')
        lines += ['wrdata wave '+' '.join(c.signals.values()), '.endc']
    return '\n'.join(lines + ['.end', ''])


def examples(pdk, output):
    """Put the coefficients in a local include. Keep devices and probes editable."""
    output.mkdir(parents=True)
    for corner in ('tt', 'ss'):
        include = ['* SKY130 HD transistor bins. See bench/pdk/files.sha256 for source hashes.']
        for tag in 'np':
            card = pdk.cards[corner, tag]
            include += [f'* {card.name}', card.render(tag+'.'+card.name.rsplit('.', 1)[1])]
        (output/f'{corner}.inc').write_text('\n'.join(include)+'\n')

    def write(name, c):
        text = deck(pdk, c, 'mirch')
        models = '\n'.join(pdk.library(c.corner))
        require(text.count(models) == 1, 'missing model declarations')
        text = text.replace(models, f'.include {c.corner}.inc')
        text = text.replace(f'Cload yy 0 {c.load_ff}f', f'Cload yy 0 {c.load_ff:.12g}f')
        launch = 'rise' if c.rising else 'fall'
        text = text.replace('.measure t20', f'.measure launch v(x) {launch}=1 level={c.vdd/2}\n.measure t20')
        notes = [f'* SKY130 HD {c.cell}_1, {c.pin} {launch}, {c.corner.upper()}',
                 '* Edit Cload.c in farads. Delay = t50 - launch. Only the active width bins are included.']
        (output/f'{name}.cir').write_text('\n'.join(notes)+'\n'+text)

    for c in cases(pdk, 'anchor'):
        cell = 'inv' if c.cell == 'inv' else f'nand2-{c.pin.lower()}'
        write(cell+('-rise' if c.output_rise else '-fall'), c)
    write('nand-limit', Case('nand2', pin='B', rising=False, ramp_ps=80, load_ff=8,
                             corner='ss', vdd=1.7, temp_c=0))
    (output/'load.json').write_bytes(Path(__file__).with_name('load.json').read_bytes())


if __name__ == '__main__':
    import argparse
    from sky130 import PDK

    parser = argparse.ArgumentParser(description='Emit short editable SKY130 HD native examples.')
    parser.add_argument('root', type=Path, help='verified input cache')
    parser.add_argument('output', type=Path, help='new example directory outside the repository')
    args = parser.parse_args()
    try:
        examples(PDK(args.root), args.output)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
