"""Generate a partial SRAM write. Inputs are picoseconds, femtofarads and microns."""
from dataclasses import dataclass


@dataclass(frozen=True)
class Case:
    width: int = 2000
    complement: bool = False
    coupling: float = 0
    access: float = 2
    neighbor: float = 4
    rows: int = 2
    columns: int = 2

    def initial(self, row, column):
        return int((row + column + self.complement) % 2)


@dataclass(frozen=True)
class Cycle:
    start: int
    plateau: int
    write: bool

    @property
    def rise(self):
        return self.start + 1100

    @property
    def fall(self):
        return self.rise + 10 + self.plateau

    @property
    def stop(self):
        return self.fall + 2110


def sequence(case):
    t = 2000
    for width, write in ((2000, False), (case.width, True), (2000, False)):
        cycle = Cycle(t, width, write)
        yield cycle
        t = cycle.stop


def probes(case, cycles):
    for j, cycle in enumerate(cycles):
        for r in range(case.rows):
            for c in range(case.columns):
                for side in ('q', 'n'):
                    node = f'{side}{r}_{c}'
                    yield f's{j}_{node}', node, 'at', cycle.stop
        low = 'n' if case.initial(0, 1) else 'q'
        yield f'half{j}', f'{low}0_1', 'max', (cycle.rise, cycle.stop)
        if case.rows > 1:
            low = 'n' if case.initial(1, 0) else 'q'
            yield f'quiet{j}', f'{low}1_0', 'max', (cycle.start, cycle.stop)
        if not cycle.write:
            high = case.initial(0, 0) ^ (j == 2)
            pair = 'b0,z0' if high else 'z0,b0'
            if j == 0 or case.width >= 500:
                yield f'read{j}', pair, 'rise', (cycle.rise, cycle.fall + 10)
            yield f'sense{j}', pair, 'at', cycle.fall


def pwl(node, knots):
    points = ' '.join(f'{t}p {v}' for t, v in knots)
    return f'V{node} {node} 0 pwl({points})'


def wordline(cycles, name='wl'):
    points = [(0, 0)]
    for a in cycles:
        points.extend([(a.rise, 0), (a.rise + 10, 1)])
        if a.plateau:
            points.append((a.fall, 1))
        points.append((a.fall + 10, 0))
    return pwl(name, points)


def driver(cycles, name, high, selected):
    """Command waveform for a rail switch with a midpoint-referenced gate."""
    on = 1.5 if high else 1
    off = -0.75
    points = [(0, off)]
    for a, active in zip(cycles, selected, strict=True):
        left, right = a.start, a.start + 1000
        if a.write and active:
            if not high:
                left = right
            right = a.stop - 2000
        elif not high:
            continue
        points.extend([(left, off), (left + 1, on), (right - 1, on), (right, off)])
    return pwl(name, points) if len(points) > 1 else f'V{name} {name} 0 {off}'


def deck(case, engine='mirch', step=10, rtol=1e-4, atol=1e-6):
    if case.rows < 1 or case.columns < 2 or case.width < 0 or min(case.access, case.neighbor) <= 0 or case.coupling < 0:
        raise ValueError(case)
    cycles = list(sequence(case))
    target = 1 - case.initial(0, 0)
    def control(col, bit):
        if col:
            return 'pre', None
        if bit == target:
            return 'drive1', None
        return 'pre', 'drive0'
    drives = [wordline(cycles), driver(cycles, 'pre', True, [False]*3),
              driver(cycles, 'drive1', True, [True]*3),
              driver(cycles, 'drive0', False, [True]*3)]
    return render(case, engine, step, rtol, atol, cycles, drives, ['wl'], control, probes(case, cycles))


def render(case, engine, step, rtol, atol, cycles, drives, words, control, measures):
    native = engine == 'mirch'
    ng = engine == 'ngspice'
    ext = '' if native else ' is=1e-30'
    lines = ['* 6T SRAM accesses, 1 V nominal supply']
    if ng:
        lines.append(f'.option klu gmin=1e-20 reltol={rtol} vntol={atol} abstol=1e-14')
    elif not native:
        lines.extend([f'.options timeint reltol={rtol} abstol=1e-12',
                      '.options device gmin=1e-20'])
    lines.extend([f'.model dn nmos (level=1 vto=0.3 kp=100u{ext})',
                  f'.model up pmos (level=1 vto=-0.3 kp=50u{ext})',
                  f'.model sw nmos (level=1 vto=0 kp=10m{ext})',
                  'Vdd dd 0 1', *drives])
    for col in range(case.columns):
        for bit, stem in ((1, 'b'), (0, 'z')):
            line = f'{stem}{col}'
            ctrl, low = control(col, bit)
            lines.extend([f'C{line} {line} 0 20f ic=1',
                          f'E{line} g{line} {ctrl} {line} 0 0.5',
                          f'M{line} {line} g{line} dd 0 sw w=1u l=1u'])
            if low:
                lines.extend([f'El{line} l{line} {low} {line} 0 0.5',
                              f'Ml{line} {line} l{line} 0 0 sw w=1u l=1u'])
        for row in range(case.rows):
            wl = words[row] if row < len(words) else '0'
            for side, other, line in (('q', 'n', 'b'), ('n', 'q', 'z')):
                x, y = f'{side}{row}_{col}', f'{other}{row}_{col}'
                initial = case.initial(row, col) ^ (side == 'n')
                w = case.access if (row, col, side) == (0, 0, 'q') else 2
                pull = case.neighbor if (row, col, initial) == (0, 1, 0) else 4
                lines.extend([f'C{x} {x} 0 2f ic={initial}',
                              f'Md{x} {x} {y} 0 0 dn w={pull}u l=1u',
                              f'Mp{x} {x} {y} dd dd up w=1u l=1u',
                              f'Ma{x} {x} {wl} {line}{col} 0 dn w={w}u l=1u'])
                if case.coupling:
                    lines.append(f'Cc{x} {line}{col} {x} {case.coupling}f ic={1-initial}')
    stop = cycles[-1].stop
    if ng:
        # ngspice .measure cannot probe v(a,b) here. These VCVSs are ideal
        # monitors with zero input admittance.
        lines.extend(['Epos pos 0 b0 z0 1', 'Eneg neg 0 z0 b0 1'])
    if native:
        lines.append(f'.tran to={stop}p init=given maxstep={step}p rtol={rtol} atol={atol}')
    else:
        lines.append(f'.tran {step}p {stop}p 0 {step}p UIC')
    for name, signal, kind, arg in measures:
        if ng and ',' in signal:
            signal = {'b0,z0': 'pos', 'z0,b0': 'neg'}[signal]
        v = f'v({signal})'
        if kind == 'at':
            expr = f'{v} at={arg}p' if native else f'find {v} at={arg}p'
            if engine == 'xyce':
                # Xyce otherwise accepts a sample up to 1 ps early.
                expr += ' minval=1e-21'
        elif kind in ('max','min'):
            expr = f'{v} {kind}' if native else f'{kind} {v}'
            expr += f' from={arg[0]}p to={arg[1]}p'
        elif kind == 'rise':
            expr = (f'{v} rise=1 level=0.1 from={arg[0]}p to={arg[1]}p'
                    if native else f'when {v}=0.1 rise=1 td={arg[0]}p')
        directive = '.measure' if native else '.measure tran'
        lines.append(f'{directive} {name} {expr}')
    return '\n'.join(lines + ['.end', ''])


if __name__ == '__main__':
    print(deck(Case()), end='')
