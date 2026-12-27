"""Size the first stage of a generated, loaded 12:1 switch-block mux."""

import argparse
import contextlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import deck
import reference


REVISION = '098710234df938655ff3e9261434c46d4f5b3990'


def simulate(args, folder, native, data, params):
    name = 'mirch' if native else 'ngspice'
    path = name + '.cir'
    (folder / path).write_text(deck.render(data, params, native, args.refine))
    command = [args.mirch, path] if native else [args.ngspice, '-n', '-b', path]
    proc = subprocess.run(command, cwd=folder, capture_output=True, text=True, timeout=120,
                          env=dict(os.environ, OMP_THREAD_LIMIT='1', OPENBLAS_NUM_THREADS='1'))
    log = proc.stderr + proc.stdout
    (folder / (name+'.log')).write_text(log)
    if proc.returncode:
        raise ValueError(f'{folder}/{name}.log: {log[:400]}')
    if not native:
        return reference.measure(folder, log)
    report = json.loads(proc.stdout)
    if report['status'] != 'ok' or report['solve'] != 'ok':
        raise ValueError(f'{folder}/mirch.log: {report["status"]}')
    result = {}
    for key, item in report['results'].items():
        unit = 'C' if key == 'charge' else 'V' if key in ('low', 'high') else 's'
        if item['status'] != 'ok' or item['unit'] != unit or not math.isfinite(item['value']):
            raise ValueError(f'{key}: {item}')
        result[key] = item['value']
    return result


def delays(row):
    for edge in ['rise', 'fall']:
        row[edge] = row['receive_'+edge] - row['launch_'+edge]
        if not 0 < row[edge] < 2e-9:
            raise ValueError(f'unexpected {edge} delay {row[edge]}')
    if row['low'] > .08 or row['high'] < .72 or row['charge'] >= 0:
        raise ValueError(f'bad output or supply polarity {row}')
    return row


class Switch:
    """COFFE run_combo callback for one sizing point with updated wire loads."""

    def __init__(self, args):
        self.args = args
        self.rows = []

    def run(self, path, parameters):
        if path != deck.TOP or any(len(v) != 1 for v in parameters.values()):
            raise ValueError('expected one switch-block sizing point')
        args = self.args
        size = args.sizes[len(self.rows)]
        folder = args.out / f'x{size}'
        folder.mkdir()
        params = {k: v[0] for k, v in parameters.items()}
        for channel in ['nmos', 'pmos'] if args.switch == 'tgate' else ['nmos']:
            key = args.switch + '_sb_mux_L1_' + channel
            if not math.isclose(params[key], size * 45e-9):
                raise ValueError(f'{key} did not take the requested width')
        if args.freeze_first_wires:
            if not self.rows:
                self.fixed = {k: v for k, v in params.items() if k.endswith(('_res', '_cap'))}
            params.update(self.fixed)
        (folder / 'parameters.json').write_text(json.dumps(params, indent=2, allow_nan=False))
        data = deck.inputs(args.switch, args.coffe)
        actual = delays(simulate(args, folder, True, data, params))
        row = dict(size=size, width_nm=45*size, mirch=actual)
        if args.ngspice:
            ref = delays(simulate(args, folder, False, data, params))
            row['ngspice'] = ref
            try:
                reference.check(actual, ref)
            except ValueError as error:
                raise ValueError(f'{folder}: {error}') from error
        self.rows.append(row)
        return {'meas_total_tfall': [actual['fall']], 'meas_total_trise': [actual['rise']]}


def choose(rows, engine, deadline):
    qualified = []
    for row in rows:
        values = row[engine]
        delay = max(values['fall'], values['rise'])
        values['energy_j'] = -.8 * values['charge']
        values['meets_deadline'] = delay <= deadline
        if values['meets_deadline']:
            qualified.append((values['energy_j'], row['width_nm']))
    return min(qualified)[1] if qualified else None


def sweep(args):
    os.chdir(args.coffe)
    if subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip() != REVISION:
        raise ValueError(f'expected COFFE revision {REVISION}')
    subprocess.run(['git', 'diff', '--exit-code', '--quiet', 'HEAD', '--', 'coffe', 'input_files'],
                   check=True)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(args.coffe))
    from coffe import fpga, tran_sizing, utils

    filename = 'bulk_example.txt' if args.switch == 'ptran' else 'bulk_tg_example.txt'
    arch = utils.load_arch_params('input_files/' + filename)
    os.chdir(args.out)
    spice = Switch(args)
    options = SimpleNamespace(quick_mode=-1., area_opt_weight=1, delay_opt_weight=1)
    chip = fpga.FPGA(dict(fpga_arch_params=arch), options, spice)
    chip.generate(True, 0)
    chip.lb_height = math.sqrt(chip.area_dict['tile'])
    chip.update_area()
    element = args.switch + '_sb_mux_L1'
    for size in args.sizes:
        fall, rise = tran_sizing.run_combo(chip, chip.sb_mux.top_spice_path,
                                          [element], [size], {}, spice)
        area = chip.area_dict['sb_mux_sram']
        spice.rows[-1].update(area_nm2=area, area_delay_nm2_s=tran_sizing.cost_function(
            area, max(fall, rise), 1, 1))
    return spice.rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('coffe', type=Path)
    parser.add_argument('out', type=Path, help='new directory for generated decks and results')
    parser.add_argument('--switch', choices=deck.DECKS, required=True)
    parser.add_argument('--retarget-ptm-4.8.3', action='store_true', required=True,
                        help='use BSIM4 4.8.3 with the PTM 4.0 parameter set')
    parser.add_argument('--mirch', type=Path, default=Path('out/models/mirch'))
    parser.add_argument('--ngspice', type=Path, help='check each point against ngspice 47 KLU')
    parser.add_argument('--freeze-first-wires', action='store_true',
                        help='diagnostic control only, reuse wire R and C from the first width')
    parser.add_argument('--refine', action='store_true', help='tighten both transient solves')
    parser.add_argument('--sizes', nargs='+', type=int, default=[2, 3, 4, 6])
    parser.add_argument('--deadline-ps', type=float, default=160)
    args = parser.parse_args()
    if min(args.sizes) < 1 or len(set(args.sizes)) != len(args.sizes):
        parser.error('choose distinct positive multiples of 45 nm')
    if not math.isfinite(args.deadline_ps) or args.deadline_ps <= 0:
        parser.error('choose a finite positive deadline')
    args.coffe, args.out, args.mirch = args.coffe.resolve(), args.out.resolve(), args.mirch.resolve()
    if args.ngspice:
        args.ngspice = args.ngspice.resolve()
    args.out.mkdir(parents=True)
    report = dict(coffe=REVISION, switch=args.switch, deadline_ps=args.deadline_ps,
                  ptm_sha256=deck.PTM, retarget='4.0 -> 4.8.3', edge_ps=1, refined=args.refine)
    if args.freeze_first_wires:
        report['fixed_wire_width_nm'] = args.sizes[0] * 45
        print('Diagnostic control with fixed wire R and C from the first point', file=sys.stderr)
    report['build'] = json.loads(subprocess.check_output([args.mirch, '--version', '--json']))
    if args.ngspice:
        report['ngspice_version'] = subprocess.check_output(
            [args.ngspice, '--version'], text=True, stderr=subprocess.STDOUT).strip()
    with (args.out / 'coffe.log').open('w') as log, contextlib.redirect_stdout(log):
        rows = sweep(args)
    deadline = args.deadline_ps * 1e-12
    winner = choose(rows, 'mirch', deadline)
    if args.ngspice:
        if (choose(rows, 'ngspice', deadline) != winner or any(
                r['mirch']['meets_deadline'] != r['ngspice']['meets_deadline'] for r in rows)):
            raise ValueError('Mirch and ngspice disagree about the sizing decision')
    report.update(rows=rows, least_energy_width_nm=winner)
    (args.out / 'results.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print('width_nm  area_um2   rise_ps   fall_ps   energy_fJ  meets_deadline')
    for row in rows:
        m = row['mirch']
        print(f"{row['width_nm']:8} {row['area_nm2']/1e6:9.4f} {m['rise']*1e12:9.3f} "
              f"{m['fall']*1e12:9.3f} {m['energy_j']*1e15:11.4f}  {m['meets_deadline']}")
    print(f'Lowest energy under {args.deadline_ps:g} ps at {winner} nm' if winner
          else f'No tested width meets {args.deadline_ps:g} ps')


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        sys.exit(str(error))
