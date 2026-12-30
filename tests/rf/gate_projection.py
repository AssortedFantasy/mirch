"""Measure the KCL defect after limiting a settled voltage waveform to the HB basis."""

import argparse
import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def waveform(exe, path, work, mixer):
    # The deck's TONE uses a cosine phase origin. Keep the explicit DC biases.
    start, stop, step, freq, node = (
        (20, 40, 2, '50Meg', 'op,on') if mixer else (7, 8, 0.1, '1G', 'out')
    )
    text = (
        path.read_text().split('.hb freq')[0].replace('tone(', 'sin(').replace('G 0)', 'G 0 0 90)')
    )
    text += f'.tran {step}p {stop}n\n.four {freq} 3 v({node})\n.end\n'
    deck, trace = work / 'settle.cir', work / 'period.npy'
    deck.write_text(text)
    p = subprocess.run(
        [exe, deck, '--trace', trace, '--trace-window', f'{start - 0.01}n', f'{stop}n'],
        check=True,
        stdout=subprocess.PIPE,
        timeout=120,
    )
    magnitude = json.loads(p.stdout)['results'][f'four.v({node})']['harmonics'][0]['magnitude']
    return np.load(trace), magnitude, start * 1e-9, (stop - start) * 1e-9


def probe(exe, model, d, g, s, b):
    samples = np.stack(np.broadcast_arrays(d, g, s, b), axis=1).astype(np.float64)
    p = subprocess.run(
        [exe, model], input=samples.tobytes(), stdout=subprocess.PIPE, check=True, timeout=30
    )
    return np.frombuffer(p.stdout, dtype=np.float64).reshape(samples.shape).T


def defect(exe, mixer, voltages, phase, omega):
    # The differential output's two equal supply feeds cancel. The remaining
    # external current is (1/R + j omega C) times differential output voltage.
    def fundamental(x):
        return 2 * np.mean(x * np.exp(-1j * phase))

    if mixer:
        op, on, s1, s2 = voltages
        lo = 0.2 * np.cos(20 * phase)
        diff = (
            probe(exe, 'mixer', op, 0.9 + lo, s1, 0)
            + probe(exe, 'mixer', op, 0.9 - lo, s2, 0)
            - probe(exe, 'mixer', on, 0.9 - lo, s1, 0)
            - probe(exe, 'mixer', on, 0.9 + lo, s2, 0)
        )
        device = fundamental(diff[0]) + 1j * omega * fundamental(diff[2])
        external = (0.005 + 1j * omega * 2e-12) * fundamental(op - on)
    else:
        out, gate = voltages
        total = probe(exe, 'nmos', out, gate, 0, 0) + probe(exe, 'pmos', out, gate, 1.2, 1.2)
        device = fundamental(total[1]) + 1j * omega * fundamental(total[3])
        external = (fundamental(gate) - 0.2) / 50
    return float(abs(device + external)), float(abs(external))


def check(args, probe_exe, work, mixer):
    number = '09' if mixer else '10'
    (path,) = args.cases.glob(f'{number}_*.cir')
    data, magnitude, start, period = waveform(args.mirch, path, work, mixer)
    # 1 and 1.05 GHz occupy bins 20 and 21 of the coherent 20 ns window.
    kept = (
        {abs(20 * k + 21 * l) for k in range(-5, 6) for l in range(-2, 3)}
        if mixer
        else set(range(12))
    )
    names = ['op', 'on', 's1', 's2'] if mixer else ['out', 'g']
    for step in (0.1, 0.05):
        n = round(period / (step * 1e-12))
        phase = np.arange(n) * (2 * np.pi / n)
        times = start + np.arange(n) * (period / n)
        if times[0] < data['time'][0] or times[-1] > data['time'][-1]:
            raise ValueError('Incomplete coherent period')
        v = np.array([np.interp(times, data['time'], data[f'v({node})']) for node in names])
        spectrum = np.fft.rfft(v)
        limited = np.zeros_like(spectrum)
        limited[:, list(kept)] = spectrum[:, list(kept)]
        clipped = np.fft.irfft(limited, n=n)
        full, load = defect(probe_exe, mixer, v, phase, 2 * np.pi / period)
        reduced, _ = defect(probe_exe, mixer, clipped, phase, 2 * np.pi / period)
        row = {
            'case': number,
            'step_ps': step,
            'peak_V': magnitude,
            'external_A': load,
            'full_error_A': full,
            'projected_error_A': reduced,
        }
        if not mixer:
            # The original energy claim concerns total current at the
            # generator, including displacement, on the transient branch.
            current = np.interp(times, data['time'], data['i(Vin)'])
            power = np.abs(np.fft.rfft(current) / n) ** 2
            row['source_fraction_0_9'] = float(
                (power[0] + 2 * sum(power[1:10])) / np.mean(current**2)
            )
            if not 0.99 < row['source_fraction_0_9'] < 0.995:
                raise ValueError(row)
        if not (full < 1e-6 and reduced > 1e-4 and load > 1e-4):
            raise ValueError(row)
        if args.report:
            print(json.dumps(row))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mirch', type=Path)
    parser.add_argument('--cases', type=Path, default=HERE.parent / 'quetta' / 'cases')
    parser.add_argument('--archive', type=Path, default=Path('out/bsim4.a'))
    parser.add_argument('--report', action='store_true')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'probe'
        subprocess.run(
            [os.environ.get('CC', 'cc'), HERE / 'gate_probe.c', args.archive, '-lm', '-o', exe],
            check=True,
        )
        for mixer in (False, True):
            work = Path(tmp) / ('mixer' if mixer else 'amplifier')
            work.mkdir()
            check(args, exe, work, mixer)


if __name__ == '__main__':
    main()
