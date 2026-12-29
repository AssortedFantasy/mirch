"""Check coherent flicker conversion against a finite Fourier sum."""
import argparse
import cmath
import json
import math
import subprocess
import sys


def circuit(carrier, exponent, phase, pole, steps, sections):
    # Vds >= 3 - 500 * (.001 / 2) * 1.6² = 2.36 V. The MOS stays
    # saturated throughout and the load pole is independent of bias.
    nodes = ['supply'] + [f'tap{i}' for i in range(1, sections)] + ['d']
    load = '\n'.join(f'R{i} {x} {y} {500/sections:.17g}'
                     for i, (x, y) in enumerate(zip(nodes, nodes[1:])))
    cap = f'Cload d 0 {1 / (math.tau * 500 * pole):.17g}' if pole else ''
    return f"""* Synchronous MOS noise modulation and demodulation
Vsup supply 0 3
Vgate gate 0 sin(1.5 .6 {carrier})
M1 d gate 0 0 chan w=1u l=1u
.model chan nmos(level=1 kp=1m vto=.5 lambda=0 nlev=3 kf=1e-25 noise_cox=.01 af={exponent})
{load}
{cap}
Vlo lo 0 sin(1 .6 {carrier} 0 0 {phase})
Bmixed out 0 V={{V(d)*V(lo)}}
.tran to={5 / carrier:.17g} maxstep={1 / carrier / steps:.17g} rtol=1e-5 atol=1e-8
.end
"""


def envelope(phase):
    # Preserve exact cancellation at 180 degrees in the oracle.
    positive = .3j if phase == 180 else -.3j * cmath.exp(1j * math.radians(phase))
    return {-1: positive.conjugate(), 0: 1., 1: positive}


def amplitude(f, k, carrier, exponent, phase, pole):
    # An input band at f+k*carrier is first shifted by h through gm, then
    # by -k-h in the mixer. Each path sees the RC at its own frequency.
    # All paths from one noise band must sum before squaring.
    mixer = envelope(phase)
    gain = 0j
    for h, a in envelope(0).items():
        frequency = f + (k+h)*carrier
        load = 1/(1+1j*frequency/pole) if pole else 1
        gain += a * load * mixer.get(-k-h, 0)
    scale = -500 * 1e-3 * math.sqrt(1e-25/(.01*1e-12))
    return scale * gain / abs(f+k*carrier)**(exponent/2)


def measure(mirch, carrier, f, exponent, phase, pole, steps, sidebands, sections=1):
    text = circuit(carrier, exponent, phase, pole, steps, sections)
    cmd = [mirch, 'pss', '-', '--period', f'{1/carrier:.17g}', '--probe', 'out',
           '--pnoise', 'M1', str(f), str(sidebands)]
    proc = subprocess.run(cmd, input=text, text=True, capture_output=True, timeout=30)
    if proc.returncode:
        raise ValueError(f'{" ".join(cmd)}\n{text}{proc.stderr[:500]}{proc.stdout[:500]}')
    row = json.loads(proc.stdout)
    source = next(s for s in row['pnoise']['contributors'] if s['name'] == 'M1.1overf')
    indices = range(-sidebands, sidebands+1)
    bands = source['sidebands']
    if [b['k'] for b in bands] != list(indices) or source['frequency_exponent'] != exponent:
        raise ValueError(f'unexpected band or exponent {source}')
    measured = [complex(b['re'], b['im']) for b in bands]
    expected = [amplitude(f, k, carrier, exponent, phase, pole) for k in indices]
    power = sum(abs(a)**2 for a in expected)
    observed = source['contribution_v2_per_hz']
    if not math.isclose(observed, sum(abs(a)**2 for a in measured), rel_tol=1e-12):
        raise ValueError(f'inconsistent spectral sum {source}')
    error = max(abs(a-b) for a, b in zip(expected, measured))
    return dict(load_sections=sections, carrier_hz=carrier, output_hz=f, phase_deg=phase, pole_hz=pole,
                exponent=exponent, sidebands=sidebands, max_step_s=1/carrier/steps,
                orbit_steps=row['stats']['orbit_steps'], expected_v2_hz=power,
                measured_v2_hz=observed, relative_psd_error=abs(observed/power-1),
                normalized_band_error=error/math.sqrt(power))


def cases():
    for f in (999999, 1000001):
        # A pole between the two multipliers lifts the coherent null.
        yield 1e6, f, 1.25, 180, None, 4096, 3
        yield 1e6, f, 1.25, 180, 1.2e6, 4096, 3
    for k in range(4):
        # k=-2 samples *negative* input frequencies. The output is neither
        # at the carrier nor at a simple submultiple of the carrier.
        yield 1e6, 1791321, .85, 37, .8e6, 4096, k
    # Cross the matrix-free boundary with an equivalent distributed load.
    yield 1e6, 1000010, 1.2, 180, 1.2e6, 2048, 2, 128
    # Tiny errors at the null are weighted by 1e9 in amplitude.
    yield 1e9, 999999999, 2, 180, None, 1000, 3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mirch', type=str, default='out/mirch')
    parser.add_argument('--json', action='store_true', help='show one JSON object per case')
    args = parser.parse_args()
    for case in cases():
        row = measure(args.mirch, *case)
        band_tolerance = 1e-3 if row['carrier_hz'] == 1e9 else 1e-5
        if not (row['relative_psd_error'] < 1e-5 and row['normalized_band_error'] < band_tolerance):
            sys.exit('Flicker discrepancy\n' + json.dumps(row))
        if args.json:
            print(json.dumps(row, allow_nan=False))


if __name__ == '__main__':
    main()
