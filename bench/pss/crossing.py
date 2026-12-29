"""Distinguish a physical edge from a phase projection in a slow tuning loop."""
import argparse
import cmath
import json
import math
from pathlib import Path
import subprocess
import sys

DECK = Path(__file__).with_name('bias_phase.cir').read_text()
OMEGA = 1e6
TAU = 1e-3
R = 1e6


def run(cmd, text):
    p = subprocess.run(cmd, text=True, capture_output=True, input=text, timeout=30)
    if p.returncode:
        sys.exit(f'{" ".join(cmd)}\n{text}{p.stdout[:500]}{p.stderr[:500]}')
    return json.loads(p.stdout)


def tone(mirch):
    # A 1 mV drive through Rz. The chosen starting phase puts the DC
    # solution of z on the periodic trajectory, eliminating RC startup.
    degrees = -math.degrees(math.atan(1/math.tau))
    stimulus = f'Vs stim 0 sin(0 1m 1k 0 0 {degrees})\nRz z stim 1Meg'
    text = DECK.replace('Rz z 0 1Meg', stimulus).split('.tran')[0]
    text += '.tran to=1.5m method=bdf maxstep=100n rtol=1e-6 atol=1e-9 maxsteps=700000\n'
    text += ''.join(f'.measure {v}{t} v({v}) at={t}u\n'
                    for t in range(250, 1501, 250) for v in 'xyz')
    values = run([mirch, '-', '--json'], text+'.end\n')['results']

    def phasor(t):
        return complex(values[f'x{t}']['value'], values[f'y{t}']['value'])

    def curvature(t):
        # Cancel startup phase and uniform rotation without unwrapping.
        t2, t3 = t + 500, t + 1000
        angle = cmath.phase(phasor(t2)**2 / (phasor(t)*phasor(t3))) / 4
        z = sum(c * values[f'z{u}']['value'] for u, c in [(t, -1), (t2, 2), (t3, -1)]) / 4
        return angle, angle + OMEGA*TAU*z

    angle, phase = [math.hypot(*x) for x in zip(curvature(250), curvature(500))]
    exact = 1e-3*OMEGA/(math.tau*1000)
    if not (math.isclose(angle, exact/math.hypot(1, math.tau), rel_tol=1e-5)
            and math.isclose(phase, exact, rel_tol=1e-5)):
        sys.exit(f'Unexpected angular responses {angle} and {phase} rad')
    return dict(angle_rad=angle, projected_phase_rad=phase, power_ratio=(phase/angle)**2)


def density(mirch, node, level, offset, order, crossing):
    method = '--crossing-noise' if crossing else '--phase-noise'
    cmd = [mirch, 'pss', '-', '--rise', node, str(level), '--warmup', '18u',
           method, 'Rz', str(offset), str(order)]
    noise = run(cmd, DECK)['phase_noise']
    if crossing and (noise['crossing_node'] != node or noise['level_v'] != level or not
                     math.isclose(noise['edge_slope_v_per_s'], OMEGA*math.sqrt(1-level**2),
                                  rel_tol=1e-4)):
        sys.exit(f'Unexpected edge or slope {noise}')
    bands = noise['contributors'][0]['sidebands']
    # At the crossing, x' = ω sqrt(1-level²). The tap adds direct
    # voltage sensitivity to z. At zero threshold it cancels the pole.
    weighted = OMEGA*TAU/math.sqrt(1-level**2) if node == 'tap' else 0
    target = {}
    for k in range(-order, order+1):
        angular = 1j*(math.tau*offset + k*OMEGA)
        gain = (OMEGA/angular + weighted)/(1 + angular*TAU)
        if not crossing:
            gain = 0 if k else OMEGA/angular
        target[k] = -math.sqrt(4*1.380649e-23*300.15*R)*gain
    total = sum(abs(x)**2 for x in target.values())
    if [b['k'] for b in bands] != list(target):
        sys.exit(f'Wrong oscillator sidebands {bands}')
    delta = max(abs(complex(b['re'], b['im'])-target[b['k']]) for b in bands)
    result = dict(node=node, level=level, method=method, offset_hz=offset, order=order,
                  predicted_rad2_hz=total, measured_rad2_hz=noise['phase_rad2_per_hz'],
                  band_error=delta/math.sqrt(total))
    if not (delta <= 1e-4*math.sqrt(total) and math.isclose(
            noise['phase_rad2_per_hz'], total, rel_tol=1e-4)):
        sys.exit(f'Unexpected oscillator response {result}')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mirch', default='out/mirch')
    parser.add_argument('--json', action='store_true')
    args = parser.parse_args()
    rows = [tone(args.mirch)]
    for offset in (10, 1000, 5000):
        for node in ('x', 'tap'):
            for crossing in (True, False):
                rows.append(density(args.mirch, node, 0, offset, 2, crossing))
    rows.append(density(args.mirch, 'tap', .5, 5000, 4, True))
    if args.json:
        print(json.dumps(rows, allow_nan=False, indent=2))


if __name__ == '__main__':
    main()
