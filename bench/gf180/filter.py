"""Screen a GF180 RC filter driving a loaded inverter at zero bias and 25 C."""
import argparse
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import field_order
import gf180
from gf180 import require
import passives


def geometry(res, mim, length_um, width_um, side_um):
    """Hand reduction in micrometres and fF, independent of the SI wrapper reader."""
    length = length_um - .000077
    width = width_um - .0296
    sheet = dict(typical=1000, ff=800, ss=1200)[res]
    scale = dict(typical=1, ff=.845, ss=1.155)[mim]
    resistance = (sheet*length + 170.9) / width
    end = .04425*width*length
    plate = scale*(1.47*side_um**2 + 1.516*side_um)
    return resistance, end*1e-15, plate*1e-15


def predict(freq, gate, resistance, end, plate):
    jw = 2j*math.pi*freq
    gain = 1 / (1 + resistance*(gate + jw*(plate + end)))
    return gain, (gain-1)/resistance - jw*end


def pair(value):
    return [value.real, value.imag]


def simulate(exe, work, mos, freq, bound=None):
    layout = ' '.join(f'{k}={v}' for k, v in gf180.LAYOUT.items())
    name = 'filter.cir'
    lines = ['* Zero-bias AC only', f'.include {mos}.lib', '.temp 25', 'Vdd dd 0 3.3',
             f'Mn out rc 0 0 nmos_3p3 w=1.2u l=280n {layout}',
             f'Mp out rc dd dd pmos_3p3 w=2.4u l=280n {layout}', 'Cout out 0 10f']
    if bound is None:
        lines.append('Vin rc 0 0 ac 1')
    else:
        r, c = bound['resistor'], bound['capacitor']
        lines += ['Vin in 0 0 ac 1', f"Rpoly in rc {r['total_ohm']}",
                  f"Cleft in 0 {r['substrate_each_F']}", f"Cright rc 0 {r['substrate_each_F']}",
                  f"Cmim rc 0 {c['total_F']}"]
    lines += [f'.ac freq={freq}', '.measure vr v(rc) real', '.measure vi v(rc) imag',
              '.measure ir i(Vin) real', '.measure ii i(Vin) imag', '.end', '']
    (work / name).write_text('\n'.join(lines))
    proc = subprocess.run([exe, '--record', name], cwd=work, text=True, capture_output=True, timeout=20)
    require(not proc.returncode, (proc.stdout + proc.stderr)[:1000])
    report = json.loads(proc.stdout)
    require(report['solve'] == report['status'] == 'ok', f'failed AC solve {report}')
    record = report['record']
    exp = record['experiment']
    require(exp['analysis'] == 'ac' and exp['temp'] == 25 and exp['freq'] == freq, 'AC conditions')
    result = report['results']
    for key in ('vr', 'vi', 'ir', 'ii'):
        reading = result[key]
        require(reading['unit'] == ('V' if key[0] == 'v' else 'A') and reading['status'] == 'ok',
                f'bad AC result {reading}')
    v, i = (complex(result[k+'r']['value'], result[k+'i']['value']) for k in 'vi')
    return v, i, [item['sha256'] for item in record['inputs']]


def receiver(exe, work, mos, freqs):
    """Characterize just the receiver with an ideal AC drive. Check its DC loading."""
    library = sha256((work / f'{mos}.lib').read_bytes()).hexdigest()
    admittance = {}
    for freq in freqs:
        v, current, hashes = simulate(exe, work, mos, freq)
        require(v == 1 and hashes[1] == library, 'wrong directly driven receiver')
        admittance[freq] = pair(-current)
    op = json.loads(subprocess.check_output([exe, 'bias', 'filter.cir', '--json'], cwd=work, timeout=20))
    require(op['solve'] == 'ok' and op['nodes']['rc'] == 0 and
            op['devices']['Vin']['terminals']['p']['i'] == 0, 'receiver requires nonzero bias')
    models = {d: {k: op['devices'][d][k] for k in ('model', 'version', 'w', 'l')} for d in ('Mn', 'Mp')}
    return dict(library_sha256=library, models=models, gate_admittance_S=admittance, gate_dc_A=0)


def reorder_body(raw):
    start = raw.index(b'.subckt ppolyf_u_1k ')
    end = raw.index(b'.ends', start)
    changed, count = re.subn(rb'(_body) (l=r_l w=r_w)(\r?\n\+r=[^\r\n]+)',
                             rb'\1\3 \2', raw[start:end])
    require(count == 1, 'expected exactly one resistor body')
    return raw[:start] + changed + raw[end:]


def diagnose(ng, root, work, report):
    """Keep original wrappers and the one explicitly requested field change separate."""
    report['ngspice_sha256'] = sha256(ng.read_bytes()).hexdigest()
    report['synthetic_ohm'] = field_order.controls(ng, work)
    for name, digest in gf180.DIGESTS.items():
        data = (root / name).read_bytes()
        require(sha256(data).hexdigest() == digest, f'changed input {name}')
        (work / name).write_bytes(data)
    source = work / 'sm141064.ngspice'
    raw = source.read_bytes()
    reordered = reorder_body(raw)
    report['reordered_sha256'] = sha256(reordered).hexdigest()
    report['isolated_ohm'] = {}
    worst = {'raw': 0, 'reordered': 0}
    for treatment, data in [('raw', raw), ('reordered', reordered)]:
        source.write_bytes(data)
        isolated = report['isolated_ohm'][treatment] = {}
        for case in report['cases']:
            m, r, c = case['mos'], case['resistor'], case['capacitor']
            base = (".temp 25\n.include 'design.ngspice'\n.param sw_stat_global=0 sw_stat_mismatch=0\n"
                    f".lib 'sm141064.ngspice' {r['section']}\n")
            device = f"ppolyf_u_1k r_length={r['length_m']} r_width={r['width_m']}"
            if r['section'] not in isolated:
                isolated[r['section']] = field_order.resistance(ng, work, base+'Vin in 0 1\nXr in 0 0 '+device)
                if treatment == 'reordered':
                    require(math.isclose(isolated[r['section']], r['total_ohm'], rel_tol=1e-7),
                            f"reordered resistor disagrees for {r['section']}")
            deck = base + f""".lib 'sm141064.ngspice' {c['section']}
.lib 'sm141064.ngspice' {m}
Vin in 0 0 ac 1
Vdd dd 0 3.3
Xr in rc 0 {device}
Xc rc 0 mim_1p5fF c_length={c['length_m']} c_width={c['width_m']}
Xn out rc 0 0 nmos_3p3 w=1.2u l=280n
Xp out rc dd dd pmos_3p3 w=2.4u l=280n
Cout out 0 10f
.option klu reltol=1e-8 abstol=1e-15 vntol=1e-10"""
            for point in case['points']:
                f = point['frequency_Hz']
                log = field_order.run(ng, work, deck, f'ac lin 1 {f} {f}\nprint v(rc)')
                match = re.search(r'v\(rc\) = (\S+),(\S+)', log)
                require(match and 'Using KLU' in log, f'no ngspice KLU gain: {log[:500]}')
                gain = complex(*map(float, match.groups()))
                require(math.isfinite(abs(gain)), f'nonfinite ngspice {treatment} gain')
                point[treatment] = pair(gain)
                error = abs(gain-complex(*point['gain']))
                worst[treatment] = max(worst[treatment], error)
                if treatment == 'reordered':
                    require(error <= 2e-7 and passes(f, gain) == point['passed'],
                            f"{treatment} {m} {r['section']} {c['section']} {c['length_m']} m {f} Hz: {error}")
            case[treatment+'_passed'] = all(passes(p['frequency_Hz'], complex(*p[treatment]))
                                            for p in case['points'])
        report[f'max_{treatment}_gain_error'] = worst[treatment]


def passes(freq, gain):
    return abs(gain) >= .96 if freq == 2_000_000 else abs(gain) <= .80


def sweep(args, work):
    reader = passives.Passives(args.root)
    axes = dict(mos=[args.mos] if args.mos else gf180.CORNERS,
                res=[args.res] if args.res else passives.CORNERS,
                mim=[args.mim] if args.mim else passives.CORNERS)
    coverage = {k: dict(mode='fixed' if len(v) == 1 else 'varied', sections=v) for k, v in axes.items()}
    freqs = [2_000_000, 12_000_000]
    report = dict(sources=gf180.SOURCES, inputs_sha256=gf180.DIGESTS,
                  mirch_sha256=sha256(args.mirch.read_bytes()).hexdigest(),
                  sw_stat_global=0, sw_stat_mismatch=0, coverage=coverage,
                  grid='Cartesian sensitivity only, joint occurrence unknown',
                  fixture=dict(rail_V=3.3, output_load_F=10e-15, drive_ac_V=1, drive_dc_V=0,
                               gain='v(rc)/v(in)', source_A='i(Vin)', mos_layout=gf180.LAYOUT),
                  screens=dict(min_gain_2MHz=.96, max_gain_12MHz=.80), receivers={}, cases=[])
    bindings = {}
    for side, res, mim in product(args.side_um, axes['res'], axes['mim']):
        bindings[side, res, mim] = reader.bind(
            res=res, mim=mim, r_length_m=args.r_length_um*1e-6, r_width_m=args.r_width_um*1e-6,
            c_length_m=side*1e-6, c_width_m=side*1e-6)
    for mos in axes['mos']:
        (work / f'{mos}.lib').write_text(gf180.library(args.root, mos))
        report['receivers'][mos] = receiver(args.mirch, work, mos, freqs)
    worst_gain = worst_current = 0
    for side, mos, res, mim in product(args.side_um, axes['mos'], axes['res'], axes['mim']):
        binding = bindings[side, res, mim]
        case = dict(mos=mos, side_um=side, **binding, points=[])
        rx = report['receivers'][mos]
        for freq in freqs:
            gate = complex(*rx['gate_admittance_S'][freq])
            predicted = predict(freq, gate, *geometry(res, mim, args.r_length_um, args.r_width_um, side))
            gain, current, hashes = simulate(args.mirch, work, mos, freq, binding)
            require(hashes[1] == rx['library_sha256'], 'wrong receiver library')
            dv, di = abs(gain-predicted[0]), abs(current-predicted[1])
            require(dv <= 1e-10 and di <= 1e-13,
                    f'{mos}/{res}/{mim} {side} um {freq} Hz: gain error {dv}, current error {di} A')
            worst_gain, worst_current = max(worst_gain, dv), max(worst_current, di)
            case['points'].append(dict(frequency_Hz=freq, deck_sha256=hashes[0], gain=pair(gain),
                                       source_A=pair(current), predicted_gain=pair(predicted[0]),
                                       predicted_source_A=pair(predicted[1]), passed=passes(freq, gain)))
        case['passed'] = all(p['passed'] for p in case['points'])
        report['cases'].append(case)
    report.update(max_gain_error=worst_gain, max_source_error_A=worst_current)
    if args.diagnose_ngspice_order:
        diagnose(args.diagnose_ngspice_order.resolve(), args.root, work, report)
    report['summary'] = []
    for side in args.side_um:
        cases = [c for c in report['cases'] if c['side_um'] == side]
        nominal = [c for c in cases if c['resistor']['section'] == 'res_typical'
                   and c['capacitor']['section'] == 'mimcap_typical']
        row = dict(side_um=side, cases=len(cases), passed=sum(c['passed'] for c in cases),
                   nominal_passives=len(nominal), nominal_passed=sum(c['passed'] for c in nominal),
                   min_2MHz=min(abs(complex(*c['points'][0]['gain'])) for c in cases),
                   max_12MHz=max(abs(complex(*c['points'][1]['gain'])) for c in cases))
        if args.diagnose_ngspice_order:
            for key in ['raw_passed', 'reordered_passed']:
                row[key] = sum(c[key] for c in cases)
        report['summary'].append(row)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('root', type=Path)
    parser.add_argument('--mirch', type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True, help='new JSON file')
    parser.add_argument('--diagnose-ngspice-order', type=Path, metavar='NGSPICE',
                        help='compare raw wrappers and a temporary copy with resistor fields reordered')
    parser.add_argument('--mos', choices=gf180.CORNERS, help='fix MOS section, default varies all five')
    for name in ('res', 'mim'):
        parser.add_argument('--'+name, choices=passives.CORNERS, help='fix section, default varies all three')
    parser.add_argument('--r-length-um', type=float, default=20)
    parser.add_argument('--r-width-um', type=float, default=1)
    parser.add_argument('--side-um', type=float, nargs='+', default=[20, 22, 24])
    args = parser.parse_args()
    args.mirch = args.mirch.resolve()
    try:
        require(not args.report.exists(), f'{args.report} already exists')
        require(len(args.side_um) == len(set(args.side_um)), 'duplicate capacitor side')
        with TemporaryDirectory() as tmp:
            report = sweep(args, Path(tmp))
        with args.report.open('x') as out:
            json.dump(report, out, indent=2, allow_nan=False)
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
