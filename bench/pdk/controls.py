"""Two diagnostic controls for the pinned ngspice 47 model integration."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

from batch import ngspice
from cases import cases, deck
from check import digest, simulate
from measure import budget
from sky130 import PDK, require


def boundary(pdk, exe):
    adjacent = PDK(pdk.root, strict=True)
    bins = [[p.cards['tt', tag].name for tag in 'np'] for p in (pdk, adjacent)]
    require(bins[0] != bins[1], 'control did not change bins')
    results = {}
    for c in cases(pdk, 'anchor'):
        values = [simulate(p, c, 'fine', exe, deck(p, c, 'fine', fine=True))['result']
                  for p in (pdk, adjacent)]
        results[c.label] = values
        delta = values[1]['delay']-values[0]['delay']
        require(abs(delta) < 1e-15, f'{c.label} adjacent bins shifted delay by {delta} s')
    return dict(bins=bins, results=results)


def integration(pdk, exe):
    c = next(cases(pdk, 'nand'))
    args = argparse.Namespace(integ=True, method='trap', step=10000, rtol=1e-5)
    source = ngspice(pdk, c, args)
    control = '''.control
set numdgt=17
run
let n = length(time)-1
let q = integ(i(vload))
let total = q[n]
let dv = v(y)[n]-v(y)[0]
print dv total
.endc
'''
    source = source.replace('.end\n', control+'.end\n')
    with TemporaryDirectory() as work:
        (Path(work)/'control.cir').write_text(source)
        proc = subprocess.run([exe, '-b', '-n', 'control.cir'], cwd=work, text=True,
                              env=dict(os.environ, OMP_THREAD_LIMIT='1', OPENBLAS_NUM_THREADS='1'),
                              capture_output=True, timeout=30)
    require(proc.returncode == 0 and 'Using KLU' in proc.stdout, proc.stderr[:500])
    pairs = re.findall(r'^(qload|dv|total)\s+=\s+(\S+)', proc.stdout, re.M)
    data = {k: float(v) for k, v in pairs}
    require(len(data) == 3, proc.stdout[-600:])
    target = c.load_ff*1e-15*data['dv']
    require(abs(target+1.7e-15) < 1e-18, f'unexpected capacitor charge {target}')
    require(abs(target-data['total']) < budget('qload', target), 'control vector failed')
    return dict(case=c.label, sha256=digest(source.encode()), expected=target,
                measure_integ=data['qload'], vector_integ=data['total'],
                measure_budgets=abs(target-data['qload'])/budget('qload', target))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ngspice', type=Path)
    args = parser.parse_args()
    try:
        pdk = PDK(args.root)
        exe = args.ngspice.resolve()
        print(json.dumps(dict(exe=digest(exe.read_bytes()), boundary=boundary(pdk, exe),
                              integration=integration(pdk, exe)), allow_nan=False))
    except (OSError, ValueError, subprocess.TimeoutExpired) as e:
        sys.exit(str(e))
