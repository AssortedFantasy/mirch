"""Exercise isolation, aliasing, branch and charge guards of --memory."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from deck import Case, deck


def check(binary, directory):
    def run(text, strategy='--memory', fallback=False):
        path = directory / 'bank.cir'
        path.write_text(text)
        p = subprocess.run([binary, strategy, path], capture_output=True, text=True, timeout=20)
        if p.returncode:
            raise ValueError(p.stderr[-350:])
        data = json.loads(p.stdout)
        if data['status'] != 'ok' or data['solve'] != 'ok':
            raise ValueError(p.stdout[-500:])
        stats = data['stats']
        if (stats['method'] == 'memory') != (strategy == '--memory' and not fallback):
            raise ValueError(stats)
        return {k: v['value'] for k,v in data['results'].items()}, stats

    def close(actual, expected, limit=5e-5):
        if not abs(actual-expected) <= limit:
            raise ValueError(f'{actual} vs {expected}, limit {limit}')

    latch = Path(__file__).parents[1] / 'analog' / 'latch.cir'
    values, _ = run(latch.read_text())
    close(values['edge'], math.log(.1 / 2e-9)*1e-9, 1e-12)
    close(values['last'],1,1e-4)

    # An isolated pass transistor conserves the common voltage 0.25 V.
    # Its triode conductance beta*(Vg-Vt-Vcm) is constant here.
    decimal = """.model lo nmos level=1 vto=.25 kp=200u
Vg g 0 1
Ca a 0 10f ic=.2
Cb b 0 10f ic=.3
Cab b a 2f ic=.1
Mpass a g b 0 lo w=1u l=1u
.tran to=70p init=given
.measure diff v(b,a) at=70p
"""
    close(run(decimal)[0]['diff'],.1/math.e,1e-6)
    conflict = decimal.replace('ic=.1','ic=.1000000001')
    p = subprocess.run([binary,'--memory','-'],input=conflict,capture_output=True,text=True)
    if not p.returncode or json.loads(p.stdout)['error']['code'] != 'E_IC':
        raise ValueError(p.stdout)

    for name in ('off', 'hidden'):
        text = Path(__file__).with_name(name+'.cir').read_text()
        values, _ = run(text)
        fine = text.replace('maxstep=1n', 'maxstep=1p').replace('maxstep=10p','maxstep=1p')
        oracle, _ = run(fine,'--generic')
        for key in oracle:
            close(values[key],oracle[key])
        if name == 'off':
            # Grounded WL no longer proves cutoff. Storage goes below
            # -VTO on the falling bitline and charge flows back in.
            close(values['held'], -.31417257548)
            close(values['nadir'], -.51228384927)
            without = '\n'.join(a for a in text.splitlines() if not a.startswith('Moff'))
            close(run(without)[0]['held'], -2/3)
            run(text.replace('kp=100u', 'kp=100u gamma=.1'), fallback=True)
            run(text.replace('.measure held v(q)', '.measure held i(vclk)'), fallback=True)
        else:
            close(values['peak'], .023024882997)
            close(values['saved'], .010361519045)

    # Selective mismatch breaks exactly one alias. Check the altered bit
    # and a physically identical-looking neighbor of the same initial parity.
    for weak in (False, True):
        base = deck(Case(rows=4, columns=7, neighbor=.5 if weak else 4))
        values, stats = run(base)
        close(stats['active_states'],16 if weak else 12,0)
        for row in range(4):
            for col in range(7):
                initial = (row+col) % 2
                changed = row == 0 and (not col or (weak and col == 1))
                close(values[f's2_q{row}_{col}'],initial ^ changed,.1)
        rev = base.splitlines()
        a = next(i for i,l in enumerate(rev) if l.startswith('Cb0 '))
        b = next(i for i,l in enumerate(rev) if l.startswith('.tran'))
        rev[a:b] = reversed(rev[a:b])
        shuffled, _ = run('\n'.join(rev))
        for k,v in values.items():
            close(shuffled[k],v,2e-12 if k.startswith('read') else 2e-4)

    # The branch with explicit coupling must retain the other rows.
    values, stats = run(deck(Case(rows=4,columns=7,coupling=.2)))
    close(stats['active_states'],30,0)
    if not .04 < values['quiet2'] < .08:
        raise ValueError('missing capacitive kick into quiet row')

    # A coupled bank has three column types. Each has two bitlines,
    # two addressed nodes and two parity classes of moving quiet cells.
    base = deck(Case(rows=9, columns=3, coupling=.2))
    values, stats = run(base)
    close(stats['active_states'],24,0)
    close(values['s2_q8_0'],values['s2_q6_0'],0)
    # A single load change splits exactly one class, even though that WL
    # never fires. Compare all queried nodes against the full DAE.
    varied = base.replace('Cq8_0 q8_0 0 2f', 'Cq8_0 q8_0 0 1f')
    values, stats = run(varied)
    close(stats['active_states'],26,0)
    expected, _ = run(varied,'--generic')
    for k,v in values.items():
        close(v,expected[k],2e-12 if k.startswith('read') else .002)

    # A 32 ps write is on opposite sides of the threshold after either
    # a parameter change or a wiring edit. Returning to baseline must
    # restore the original decision, including under batch reuse.
    base = deck(Case(width=32))
    edited = deck(Case(width=32, coupling=.2))
    param = base.replace('.model dn', '.param access=2u\n.model dn')
    param = param.replace('Maq0_0 q0_0 wl b0 0 dn w=2u', 'Maq0_0 q0_0 wl b0 0 dn w={access}')
    (directory/'plain.cir').write_text(param)
    (directory/'links.cir').write_text(edited)
    script = ('a plain.cir\nb - access=1.5u\nc - access=1u\nd -\n'
              'e links.cir\nf plain.cir\n')
    p = subprocess.run([binary, '--memory', '--batch', '--reuse'], cwd=directory, input=script,
                       text=True, capture_output=True, timeout=20)
    if p.returncode:
        raise ValueError(p.stderr[-350:])
    for line,tag,expected in zip(p.stdout.splitlines(), 'abcdef', [1,0,0,1,0,1], strict=True):
        result = json.loads(line)
        if result['case'] != tag or result['status'] != 'ok' or result['stats']['method'] != 'memory':
            raise ValueError(f'invalid batch response {line[-350:]}')
        for j in (1,2):
            close(result['results'][f's{j}_q0_0']['value'],expected,.1)


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        try:
            check(Path(sys.argv[1]).resolve(),Path(tmp))
        except Exception as exc:
            sys.exit(f'{exc}\nReplay with {sys.executable} {" ".join(sys.argv)}')
