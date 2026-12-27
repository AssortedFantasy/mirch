"""Time ordered SKY130 load sweeps with ngspice controls or Mirch --batch."""
import argparse
from dataclasses import asdict, replace
import json
from math import isfinite
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

from cases import cases, deck
from check import digest
from measure import budget, compare
from sky130 import MANIFEST, PDK, require


FIELDS = dict(t20='s', t50='s', t80='s', charge='C', qload='C', initial_y='V', final_y='V')


def native(pdk, c, args):
    source = deck(pdk, c, 'mirch', step=args.step, rtol=args.rtol, atol=args.atol)
    wrong = 'fall' if c.output_rise else 'rise'
    probes = f'.measure reverse v(y) {wrong}=1 level={c.vdd/2}\n.measure initial_y v(y) at=0\n'
    return source.replace('.end\n', probes+'.end\n')


def ngspice(pdk, c, args):
    source = deck(pdk, c, 'flat').split('.option klu', 1)[0]
    lines = [f'.option klu method={args.method} trtol=1 reltol={args.rtol} vntol=1e-10 abstol=1e-15',
             f'.tran 1p 10n 0 {args.step}p']
    direction = 'rise' if c.output_rise else 'fall'
    lines += [f'.measure tran t{pct} when v(y)={pct*c.vdd/100} {direction}=1' for pct in (20, 50, 80)]
    if args.integ:
        lines += ['.measure tran charge integ i(vdd) from=0 to=10n',
                  '.measure tran qload integ i(vload) from=0 to=10n']
    return source+'\n'.join(lines+['.end', ''])


def ng_meter(c, integ):
    # Use the sum of changes in the Boolean vector as the crossing count.
    lines = ['run', 'let n = length(time)-1', f'let edge = (v(y) > {c.vdd/2})',
             'let d = abs(edge[1,n]-edge[0,n-1])', 'let nedge = mean(d)*length(d)',
             'let initial_y = v(y)[0]', 'let final_y = v(y)[n]', 'print nedge initial_y final_y']
    if not integ:
        lines += ['let dd = integ(i(vdd))', 'let cap = integ(i(vload))',
                  'let qload = cap[n]', 'let charge = dd[n]', 'print charge qload']
    return lines


def requests(pdk, suite, path, args):
    ng = args.engine == 'ngspice'
    commands = ['SKY130 sweep', '.control', 'set numdgt=17'] if ng else []
    hashes = {}
    prev, name = None, None
    for i, c in enumerate(suite):
        shape = replace(c, load_ff=0, liberty=None)
        reload = args.reload or shape != prev
        if reload:
            name = f'point{i}.cir'
            source = (ngspice if ng else native)(pdk, c, args)
            (path/name).write_text(source)
            hashes[name] = digest(source.encode())
        if ng:
            if i:
                commands.append('destroy all')
                if reload:
                    commands.append('remcirc')
            commands += [f'echo case{i}', f'source {name}' if reload else f'alter cload = {c.load_ff}f']
            commands += ng_meter(c, args.integ)
        else:
            edit = '' if reload else f' Cload.c={c.load_ff}f'
            commands.append(f'case{i} {name}{edit}')
        prev = shape
    script = '\n'.join(commands+(['quit', '.endc', '.end'] if ng else [])+[''])
    if ng:
        (path/'batch.cir').write_text(script)
    return script, hashes


def read_ng(text):
    require('Using KLU' in text, text[-600:])
    pairs = re.findall(r'^(\S+)\s+=\s+(\S+)', text, re.M)
    data = {k: float(v) for k, v in pairs if k in FIELDS or k == 'nedge'}
    require(abs(data.pop('nedge', 0)-1) < 1e-8 and data.keys() == FIELDS.keys(), text[-600:])
    return data


def read_native(i, text):
    row = json.loads(text)
    require(row['case'] == f'case{i}' and row['solve'] == 'ok' and row['status'] == 'incomplete',
            text[:1000])
    items = row['results']
    require(items['reverse']['status'] == 'no_crossing_in_window', text[:1000])
    for key, unit in FIELDS.items():
        require(items[key]['unit'] == unit and items[key]['status'] == 'ok', text[:1000])
    return {k: items[k]['value'] for k in FIELDS}


def worker(args):
    ng = args.engine == 'ngspice'
    pdk = PDK(args.root)
    suite = list(cases(pdk, args.suite))
    with TemporaryDirectory() as work:
        script, hashes = requests(pdk, suite, Path(work), args)
        command = [args.exe.resolve(), *(['-n', '-b', 'batch.cir'] if ng else ['--batch'])]
        run = subprocess.run(command, cwd=work, text=True, capture_output=True, timeout=600,
                             input='' if ng else script)
        # Mirch returns 1 for the deliberately absent reverse edge. Inspect each status.
        require(run.returncode == (0 if ng else 1) and 'Error' not in run.stderr,
                run.stderr[:800]+run.stdout[-600:])
        if ng:
            chunks = re.split(r'^case(\d+)$', run.stdout, flags=re.M)
            require(chunks[1::2] == list(map(str, range(len(suite)))), 'ngspice case order')
            values = [read_ng(txt) for txt in chunks[2::2]]
        else:
            values = [read_native(i, line) for i, line in enumerate(run.stdout.splitlines())]
        require(len(values) == len(suite), 'wrong result count')
    print(json.dumps(dict(results=values, decks=hashes, script=digest(script.encode()),
                          worker_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          simulator_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss),
                     allow_nan=False))


def validate(c, v, ref):
    require(all(map(isfinite, v.values())), f'nonfinite result {v}')
    start, end = (0, c.vdd) if c.output_rise else (c.vdd, 0)
    dv = v['final_y']-v['initial_y']
    expected = c.load_ff*1e-15*dv
    data = dict(delay=v['t50']-1e-9-c.ramp_ps*.5e-12, slew=abs(v['t80']-v['t20']),
                energy=-c.vdd*v['charge'], qload=v['qload'])
    return dict(**compare(data, ref), initial=abs(v['initial_y']-start)/.001,
                final=abs(v['final_y']-end)/.001,
                conservation=abs(v['qload']-expected)/budget('qload', expected))


def reference(args):
    with args.reference.open() as f:
        header = json.loads(next(f))
        require(header['suite'] == args.suite and header['sha256']['manifest'] == digest(MANIFEST.read_bytes()),
                'wrong reference suite or manifest')
        rows = [json.loads(s) for s in f]
    pdk = PDK(args.root)
    suite = list(cases(pdk, args.suite))
    require(rows.pop()['count'] == len(suite), 'incomplete reference')
    for c, row in zip(suite, rows, strict=True):
        require(row['case'] == asdict(c) and not row['errors'], f'bad reference {row["id"]}')
        mode = row['reference']
        source = deck(pdk, c, mode, fine=mode == 'fine')
        require(row['runs'][mode]['sha256'] == digest(source.encode()), 'reference deck changed')
    return suite, rows


def run(args):
    suite, rows = reference(args)
    exe_hash = digest(args.exe.read_bytes())
    start = time.perf_counter_ns()
    proc = subprocess.run([sys.executable, __file__, *sys.argv[1:], '--worker'], capture_output=True,
                          text=True, env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_THREAD_LIMIT='1',
                                              OMP_NUM_THREADS='1', LC_ALL='C'))
    require(proc.returncode == 0, proc.stderr[:1400])
    output = json.loads(proc.stdout)
    output['wall_s'] = (time.perf_counter_ns()-start)*1e-9
    require(exe_hash == digest(args.exe.read_bytes()), 'simulator changed during run')
    errors = [validate(c, v, row['runs'][row['reference']]['result'])
              for c, v, row in zip(suite, output['results'], rows, strict=True)]
    worst, index, metric = max((v, i, k) for i, d in enumerate(errors) for k, v in d.items())
    failed = sum(max(d.values()) > 1 for d in errors)
    output.update(command=sys.argv, exe=exe_hash, errors=errors, failures=failed,
                  reference=digest(args.reference.read_bytes()))
    with args.report.open('x') as f:
        print(json.dumps(output, allow_nan=False), file=f)
    summary = (f'{args.engine} {len(rows)} cases {output["wall_s"]:.6f}s {failed} failed, '
               f'worst {rows[index]["id"]} {metric} {worst:.6g} budgets')
    if failed:
        raise ValueError(summary)
    if args.show:
        print(summary)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('engine', choices=['mirch', 'ngspice'])
    parser.add_argument('exe', type=Path)
    parser.add_argument('--suite', choices=('anchor', 'liberty', 'nand'), default='liberty')
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True)
    parser.add_argument('--rtol', type=float, required=True)
    parser.add_argument('--step', type=float, required=True, help='maximum step in ps')
    parser.add_argument('--atol', type=float, default=1e-5)
    parser.add_argument('--method', choices=('trap', 'gear'), default='trap')
    parser.add_argument('--integ', action='store_true', help='ngspice .measure integ negative control')
    parser.add_argument('--reload', action='store_true')
    parser.add_argument('--show', action='store_true')
    parser.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    options = parser.parse_args()
    if options.engine == 'mirch' and (options.integ or options.method == 'gear'):
        parser.error('--integ and --method gear are ngspice options')
    try:
        (worker if options.worker else run)(options)
    except (ValueError, OSError, subprocess.TimeoutExpired) as e:
        sys.exit(str(e))
