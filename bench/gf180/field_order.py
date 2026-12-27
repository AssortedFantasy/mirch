"""Isolate a behavioral resistor field-order discrepancy. No PDK required."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


def run(ngspice, work, circuit, command):
    source = (f'* resistor order probe\n{circuit}\n.control\nset numdgt=17\n'
              f'{command}\nquit\n.endc\n.end\n')
    (work / 'probe.cir').write_text(source)
    proc = subprocess.run([ngspice, '-b', '-n', 'probe.cir'], cwd=work, capture_output=True,
                          text=True, timeout=20)
    log = proc.stdout + '\n' + proc.stderr
    if proc.returncode or re.search('error|warning|aborted|fatal', log, re.I):
        raise ValueError(f'ngspice failed: {log[:1000]}')
    return log


def resistance(ngspice, work, circuit):
    log = run(ngspice, work, circuit, 'op\nprint -1/i(vin)')
    match = re.search(r'-1/i\(vin\) = (\S+)', log)
    if not match or not math.isfinite(value := float(match[1])) or value <= 0:
        raise ValueError(f'no positive resistance: {log[:1000]}')
    return value


def controls(ngspice, work):
    common = 'Vin x 0 1\n.model rmod r\n.param len=20u wid=1u\nR1 x 0 rmod '
    expr = "r='20000+abs(v(x,0))'"
    orders = dict(length_first='l=len w=wid '+expr, width_first='w=wid l=len '+expr,
                  resistance_first=expr+' l=len w=wid', literal_dimensions='l=20u w=1u '+expr,
                  constant='l=len w=wid r=20001')
    return {name: resistance(ngspice, work, common + line) for name, line in orders.items()}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ngspice', type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        print(json.dumps(controls(args.ngspice.resolve(), Path(tmp)), indent=2))
