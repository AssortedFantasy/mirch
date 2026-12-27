"""Editable ASAP7 experiments in the canonical LVS port order."""

# Cell basename, terminal connections, observed node and ideal stimuli.
CIRCUITS = {
    'mux': ('MUX2x1', 'a b sel vdd 0 y', 'y', '''Va a 0 0
Vb b 0 .7
Vsel sel 0 pulse(0 .7 20p 20p 20p {plateau} 1n)'''),
    'nand': ('NAND2x1', 'a b vdd 0 y', 'y', '''Va a 0 pulse(0 .7 20p 20p 20p 100p 1n)
Vb b 0 .7'''),
    'adder': ('FAx1', 'a b ci con sn vdd 0', 'sn', '''Vci ci 0 pulse(0 .7 20p 20p 20p 100p 1n)
Va a 0 0
Vb b 0 .7
Ccon con 0 2f'''),
    'flop': ('DFFASRHQNx1', 'clk d qn resetn setn vdd 0', 'qn',
             '''Vclk clk 0 pulse(0 .7 80p 20p 20p 40p 120p)
Vd d 0 pulse(0 .7 25p 20p 20p 100p 1n)
Vrst resetn 0 pwl(0 0 10p 0 30p .7)
Vs setn 0 .7'''),
}


def body(test, view, suffix, process=''):
    name, pins, output, stimulus = CIRCUITS[test]
    cell = f'{name}_ASAP7_75t_{suffix}'
    if test == 'mux':
        stimulus = '.param plateau=100p\n' + stimulus
    return f'''* ASAP7 {cell}, {view} in LVS port order
{process}.include {view}/{cell}.inc
Vdd vdd 0 .7
{stimulus}
Cload {output} 0 2f
Xu {pins} {cell}
.temp 25
.tran to=300p maxstep=1p rtol=.0001 atol=1e-6
.measure rise v({output}) rise=1 level=.35
.measure fall v({output}) fall=1 level=.35
.measure peak v({output}) max
.measure charge i(Vdd) integral
'''


def experiments(views, suffix, sections):
    """Every corner sees the same stimulus, load and cell instance."""
    for view in views:
        for test in CIRCUITS:
            base = f'{test}-{view}'
            if not sections:
                yield base + '.cir', body(test, view, suffix, '.include ../process.inc\n') + '.end\n'
                continue
            yield base + '.inc', body(test, view, suffix)
            for section in sections:
                yield f'{section}/{base}.cir', (f'.lib ../../process.lib {section}\n'
                                                f'.include ../{base}.inc\n.end\n')
