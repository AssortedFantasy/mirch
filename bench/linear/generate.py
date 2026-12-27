"""Generate sparse solver trials, including switching loads on a stitched power grid."""
import argparse
import random


def bus(n):
    """Eight adjacent ladders with independently perturbed parasitics."""
    rng = random.Random(184)
    for lane in range(8):
        if lane == 0:
            src = 'in'
        else:
            src = f'g{lane}'
            if lane in (1, 4):
                yield f'Vg{lane} {src} 0 1.8'
            else:
                a, b = (0, 1.8) if lane%2 else (1.8, 0)
                t = 100 + 25*lane
                yield (f'Vg{lane} {src} 0 pwl(0 {a} {t}p {a} {t+100}p {b} '
                       f'{t+900}p {b} {t+1000}p {a})')
        yield f'Mn{lane} y{lane} {src} 0 0 n w=1u l=180n'
        yield f'Mp{lane} y{lane} {src} vdd vdd p w=2u l=180n'
        for step in range(1,n+1):
            i = 8*step + lane
            yield f'Rw{i} y{i-8} y{i} {rng.uniform(2400,4000)/n:.17g}'
            yield f'Cg{i} y{i} 0 {rng.uniform(120,200)/n:.17g}f'
            if lane:
                yield f'Cc{i} y{i-1} y{i} {rng.uniform(45,85)/n:.17g}f'
    yield '.tran to=2n maxstep=50p rtol=.01 atol=.001'
    yield f'.measure sample v(y{8*n}) at=1n'
    yield f'.measure final v(y{8*n}) at=2n'
    yield f'.measure victim v(y{8*n+1}) max'
    yield '.measure charge i(Vdd) integral'


def clamps(n):
    """A distributed RC grid with four internal diode clamps."""
    yield 'Vdd drive 0 pwl(0 0 100p 0 200p 1.8 1n 1.8 1.1n 0)'
    yield '.model d d (is=1e-14)'
    yield 'Rdriver drive y0 100'
    for i in range(n*n):
        yield f'C{i} y{i} 0 {420/n/n:.17g}f'
        if i%n:
            yield f'R{i} y{i-1} y{i} 50'
        if i >= n:
            yield f'Rv{i} y{i-n} y{i} 50'
    for k, i in enumerate((n*n//8, n*n//3, n*n//2, 3*n*n//4)):
        yield f'D{k} y{i} 0 d'
    yield '.tran to=2n maxstep=40p rtol=.005 atol=.0005'
    yield f'.measure sample v(y{n*n-1}) at=1n'
    yield f'.measure final v(y{n*n-1}) at=2n'
    yield '.measure charge i(Vdd) integral'


def planes(n, strap=False, dc=False):
    """Orthogonal metal layers with missing vias and a remote point load."""
    if n < 2:
        raise ValueError('the planes family needs at least two rows and columns')
    load = n*n-1
    yield 'Vdd supply 0 1'
    yield 'Rdriver supply y0 .1'
    drive = '.08' if dc else 'pwl(0 0 100p 0 200p .08 1n .08 1.1n 0)'
    yield f'Iload z{load} 0 {drive}'
    for i in range(n*n):
        row, col = divmod(i,n)
        if col:
            yield f'Rh{i} y{i-1} y{i} .08'
        if row:
            yield f'Rv{i} z{i-n} z{i} .11'
        if row == 0 or col == n-1 or (7*row+3*col)%13:
            yield f'Rvia{i} y{i} z{i} .04'
        if not dc:
            yield f'Ch{i} y{i} 0 {18/n/n:.17g}p'
            yield f'Cv{i} z{i} 0 {22/n/n:.17g}p'
    if strap:
        yield 'Rfeed y0 tap .09'
        yield f'Rstrap tap z{load} .16'
        if not dc:
            yield 'Cdecap tap 0 3p'
    if dc:
        yield '.op'
        yield f'.measure far v(z{load})'
        yield '.measure supply i(Vdd)'
        return
    yield '.tran to=2n maxstep=40p rtol=.001 atol=.00001'
    yield '.measure contact v(y0) at=1n'
    yield f'.measure sample v(z{load}) at=1n'
    yield f'.measure minimum v(z{load}) min'
    yield f'.measure final v(z{load}) at=2n'
    yield '.measure charge i(Vdd) integral'


def deck(family, n):
    if family == 'planes':
        yield from planes(n)
        return
    if family == 'clamps':
        yield from clamps(n)
        return
    coupling = ' cgd=1f' if family == 'miller' else ''
    yield f'.model n nmos (level=1 vto=.45 kp=200u lambda=.04{coupling})'
    yield '.model p pmos (level=1 vto=-.45 kp=100u lambda=.04)'
    yield 'Vdd vdd 0 1.8'
    yield 'Vin in 0 pwl(0 0 100p 0 200p 1.8 1n 1.8 1.1n 0)'
    if family == 'bus':
        yield from bus(n)
        return
    for j in range(n if family in ('chain', 'miller') else 1):
        src = 'in' if not j else f'y{j-1}'
        yield f'Mn{j} y{j} {src} 0 0 n w=1u l=180n'
        yield f'Mp{j} y{j} {src} vdd vdd p w=2u l=180n'
        yield f'C{j} y{j} 0 10f'
    if family == 'mesh':
        for j in range(n*n):
            yield f'Cg{j} y{j} 0 1f'
            if j % n:
                yield f'Rh{j} y{j} y{j-1} 100'
                yield f'Ch{j} y{j} y{j-1} 0.5f'
            if j >= n:
                yield f'Rv{j} y{j} y{j-n} 100'
        n *= n
    yield '.tran to=2n maxstep=50p rtol=.01 atol=.001'
    if family == 'miller':
        yield '.measure overshoot v(y0) max'
        yield '.measure undershoot v(y0) min'
    yield f'.measure sample v(y{n-1}) at=1n'
    yield f'.measure final v(y{n-1}) at=2n'
    yield '.measure charge i(Vdd) integral'


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('family', choices=['chain', 'miller', 'mesh', 'bus', 'clamps', 'planes'])
    p.add_argument('size', type=int)
    p.add_argument('--strap', action='store_true', help='add the extra path on the planes trial')
    p.add_argument('--dc', action='store_true', help='hold the planes load at 80 mA for a single bias')
    args = p.parse_args()
    if (args.strap or args.dc) and args.family != 'planes':
        p.error('--strap and --dc require the planes family')
    lines = planes(args.size, args.strap, args.dc) if args.family == 'planes' else deck(args.family, args.size)
    print('\n'.join(lines))
