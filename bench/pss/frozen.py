"""Compare periodic compact spectra against a DFT of static sweeps."""
import argparse
import cmath
import json
import math
import subprocess
import sys

BSIM = """w=1u l=180n
.model n nmos (level=54 version=4.8.3 vth0=.4 u0=.05 tnoimod={} fnoimod=0 kf=1e-25)"""
CMG = """l=30n nfin=2
.model n nmos (level=111 rdsmod=2)"""


def run(cmd, text):
    p = subprocess.run([*cmd, '-'], input=text, text=True, capture_output=True, timeout=30)
    if p.returncode:
        sys.exit(f'{" ".join(cmd)} -\n{text}{p.stdout[:500]}{p.stderr[:500]}')
    return json.loads(p.stdout)


def compare(mirch, flags, name, card, reverse, reversal):
    pins = '0 g d' if reverse else 'd g 0'
    sense = 1 if reversal else 1000
    device = f'M1 {pins} 0 n {card}\nHsense out 0 Vd {sense}\n'
    drive = ('Vg g 0 .8\nVd d 0 sin(0 .1 1Meg)\n' if reversal else
             'Vg g 0 sin(.8 .25 1Meg)\nVd d 0 .4\n')
    orbit = drive + device + '.tran to=1u maxstep=500p\n.end\n'
    output = run([mirch, 'pss', *flags, '--period', '1u', '--probe', 'out',
                  '--pnoise', 'M1', '100k', '2', '--frozen-compact-noise'], orbit)['pnoise']

    # All four terminals are clamped. A transresistance reads the
    # noisy terminal. Each active source has only a real path to this port.
    # Compute the signed Fourier sum on an independent, uniform bias grid.
    target = {}
    order = range(-2, 3)
    # Use midpoints to avoid sampling a reversal at exactly zero bias.
    count = 256 if reversal else 64
    for j in range(count):
        theta = math.tau*(j+.5 if reversal else j)/count
        gate = .8 if reversal else .8 + .25*math.sin(theta)
        drain = .1*math.sin(theta) if reversal else .4
        bias = f'Vg g 0 {gate:.17g} ac 1\nVd d 0 {drain:.17g}\n'
        static = bias + device + '.ac lin 11 100k 2100k\n.measure n v(out) mag\n.end\n'
        row = run([mirch, 'noise', *flags, '--input', 'Vg', '--contributors'], static)
        spectra = {p['hz']: p['source_output_psd'] for p in row['results']['n']['points']}
        for k in order:
            densities = spectra[abs(100000+1000000*k)]
            for source, psd in zip(row['sources'], densities, strict=True):
                # Reversing D/S swaps the channel's white current arrow.
                # Flicker follows bias direction, and CORL tracks the active drain.
                sign = 1 if reverse and source.startswith('M1.id') else -1
                if drain < 0 and ('1overf' in source or 'corl' in source):
                    sign = 1
                bands = target.setdefault(source, dict.fromkeys(order, 0j))
                bands[k] += sign*math.sqrt(psd)*cmath.exp(1j*k*theta)/count

    observed = output['contributors']
    if sorted(s['name'] for s in observed) != sorted(target):
        sys.exit(f'{name} changed source identities between static and periodic solves')
    errors = {}
    tolerance = 1e-4 if reversal else 1e-5
    for source in observed:
        key = source['name']
        bands = source['sidebands']
        if [b['k'] for b in bands] != list(order):
            sys.exit(f'{name} {key} changed sideband set')
        exact = target[key]
        norm = math.sqrt(sum(abs(a)**2 for a in exact.values()))
        delta = max(abs(complex(b['re'], b['im'])-exact[b['k']]) for b in bands)
        if not (delta <= norm*tolerance and math.isclose(source['contribution_v2_per_hz'], norm**2,
                                                   rel_tol=tolerance)):
            sys.exit(f'{name} {key} reverse={reverse} error {delta} V/√Hz on {norm} V/√Hz')
        if norm:
            errors[key] = delta/norm
    if not any('1overf' in k for k in errors) or not any('.id' in k for k in errors):
        sys.exit(f'{name} has no active channel or flicker generator')
    if 'tnoimod=2' in card and 'M1.corl' not in errors:
        sys.exit(f'{name} has no active correlated generator')
    return dict(model=name, reversed_pins=reverse, drain_reversal=reversal,
                normalized_band_errors=errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mirch', default='out/mirch')
    parser.add_argument('--osdi', help='also exercise BSIM-CMG 111 using this module')
    parser.add_argument('--json', action='store_true')
    parser.add_argument('--drain-reversal', action='store_true', help='drive the drain through 0 V')
    args = parser.parse_args()
    cards = [((), f'BSIM4 TNOIMOD={i}', BSIM.format(i)) for i in (0, 2)]
    if args.osdi:
        cards.append((('--osdi', args.osdi), 'BSIM-CMG 111', CMG))
    for flags, name, card in cards:
        for reverse in (False, True):
            row = compare(args.mirch, flags, name, card, reverse, args.drain_reversal)
            if args.json:
                print(json.dumps(row, allow_nan=False))


if __name__ == '__main__':
    main()
