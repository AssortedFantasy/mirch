"""Print time, memory and absolute errors from one or more connected.py reports as CSV."""

import argparse
import csv
import json
import sys
from pathlib import Path
from statistics import median


def rows(files):
    seen = {}
    for path in files:
        report = json.loads(path.read_text())
        for name, case in report['cases'].items():
            for engine, flag in [('mirch', '--skip-mirch'), ('ngspice', '--skip-ng')]:
                if flag not in report['command'] and engine not in case['runs']:
                    yield [
                        name,
                        path.stem,
                        engine,
                        'unavailable',
                        0,
                        *([None] * 9),
                        report['sha256'][engine],
                        ' / '.join(case['errors']),
                        None,
                    ]
            if not case['runs']:
                continue
            signature = (
                report['sha256']['manifest'],
                report['sha256']['ngspice'],
                [r['sha256'] for r in case['reference']],
            )
            if seen.setdefault(name, signature) != signature:
                raise ValueError(f'{path}: {name} has a different reference')
            for engine, runs in case['runs'].items():
                timings = [r['wall_s'] * 1e3 for r in runs]
                processes = [r['process_s'] * 1e3 for r in runs]
                cpu = [r['simulator_cpu_s'] * 1e3 for r in runs if 'simulator_cpu_s' in r]
                diagnostics = [v for v in case['errors'] if v.startswith(engine)]
                status = 'pass' if 'audited_points' in runs[0] else 'unaudited'
                if diagnostics:
                    status = 'failed'
                yield [
                    name,
                    path.stem,
                    engine,
                    status,
                    len(runs),
                    median(timings),
                    min(timings),
                    max(timings),
                    median(processes),
                    max(r['simulator_kib'] for r in runs),
                    runs[0]['stats'].get('points', runs[0]['stats'].get('steps', 0) + 1),
                    *(
                        max(r['error'][kind]['absolute'] for r in runs) * scale
                        for kind, scale in [('s', 1e12), ('V', 1e6), ('C', 1e15)]
                    ),
                    report['sha256'][engine],
                    ' / '.join(diagnostics),
                    median(cpu) if len(cpu) == len(runs) else None,
                ]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reports', nargs='+', type=Path)
    args = parser.parse_args()
    try:
        table = sorted(rows(args.reports), key=lambda r: r[0])
    except (ValueError, OSError, KeyError) as e:
        sys.exit(str(e))
    output = csv.writer(sys.stdout, lineterminator='\n')
    output.writerow(
        [
            'design',
            'report',
            'engine',
            'status',
            'n',
            'median_ms',
            'min_ms',
            'max_ms',
            'process_median_ms',
            'simulator_peak_kib',
            'accepted_points',
            'max_time_ps',
            'max_voltage_uv',
            'max_charge_fc',
            'binary_sha256',
            'diagnostic',
            'simulator_cpu_median_ms',
        ]
    )
    output.writerows(table)
