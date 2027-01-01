"""Compare a GF180 metal/MIM/BSIM4 receiver with pinned ngspice wrappers."""
import argparse
from bisect import bisect_left
from hashlib import sha256
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import gf180
from gf180 import require
from passives import Passives
from filter import reorder_body
from validate import invoke

HERE = Path(__file__).resolve().parent
DEADLINE = 1.7e-9
LIMITS = dict(edge=1e-12, initial=1e-7, sense=5e-6)


def cases():
    base = (HERE / 'biased.cir').read_text()
    for label, temp, corner in [('nominal', 25, 'typical'), ('hot', 125, 'ss')]:
        for width in ('0.5', '1'):
            deck = base.replace('.temp 25', f'.temp {temp}').replace('r_width=.5u', f'r_width={width}u')
            yield f'{label}_{width}um', deck, (corner, corner, corner, None)
    yield 'return', (HERE / 'holdout.cir').read_text(), ('fs', 'ff', 'ss', None)
    poly = base.replace('2 mm metal-1 run', 'Three-terminal poly').replace('.temp 25', '.temp 85').replace(
        'rc rm1 r_length=2000u r_width=.5u', 'rc sub ppolyf_u_1k r_length=20u r_width=1u\nVsub sub 0 .2')
    yield 'poly', poly.replace('30u c_width=40u', '10u c_width=10u'), ('sf', 'ss', 'ff', None)
    # Two different rails, one extra process axis. Hold the other
    # corners fixed so the MOS capacitor alone can change the decision.
    tuned = base.replace('r_width=.5u', 'r_width=.55u').replace('0 .8 1n .8', '0 .2 1n .2')
    tuned = tuned.replace('Xn out', '''Xct rc 0 nmoscap_3p3 c_length=12u c_width=10u
Xc2 rc dd pmoscap_3p3_b c_length=6u c_width=12u
Xn out''')
    for cap in ('ff', 'typical', 'ss'):
        yield 'moscap_'+cap, tuned, ('fs', 'ss', 'ff', cap)


def measurements(path):
    rows = [tuple(map(float, row.split())) for row in path.read_text().splitlines()]
    require(rows and all(len(row) == 3 and all(map(math.isfinite, row)) for row in rows), 'bad trace')
    time, gate, out = zip(*rows)
    require(time[0] == 0 and time[-1] >= 6e-9 and all(a < b for a, b in zip(time, time[1:])),
            'incomplete transient')
    crossings = []
    for i, (a, b) in enumerate(zip(out, out[1:])):
        if (a < 1.65) != (b < 1.65):
            crossings.append(time[i] + (time[i+1]-time[i])*(1.65-a)/(b-a))
    require(len(crossings) == 1, f'expected one receiver edge, got {crossings}')
    j = bisect_left(time, 2e-9)
    fraction = (2e-9-time[j-1])/(time[j]-time[j-1])
    return dict(initial=gate[0], sense=gate[j-1]+fraction*(gate[j]-gate[j-1]), edge=crossings[0])


def reference(ngspice, work, source, corners, fine, diagnostic=False):
    mos, res, mim, moscap = corners
    step, reltol = ('.5p', '1e-8') if fine else ('1p', '1e-7')
    # The original poly wrapper can abort at the ramp with the strict
    # settings. Preserve its loose diagnostic separately from both refinements.
    controls = ('reltol=1e-4 abstol=1e-10 vntol=1e-6' if diagnostic else
                f'reltol={reltol} abstol=1e-15 vntol=1e-10')
    circuit = source.split('.tran')[0]
    if moscap:
        # With tighter absolute tolerances ngspice 47 collapses at the
        # wrapper's internal current probe before the input ramp.
        controls = f'reltol={reltol} abstol=1e-10 vntol=1e-6'
        circuit = f".lib 'sm141064.ngspice' moscap_{moscap}\n" + circuit
    deck = f"""* GF180 receiver
.include 'design.ngspice'
.param sw_stat_global=0 sw_stat_mismatch=0
.lib 'sm141064.ngspice' res_{res}
.lib 'sm141064.ngspice' mimcap_{mim}
.lib 'sm141064.ngspice' {mos}
{circuit}
.option klu method=gear {controls} trtol=1
.control
set numdgt=17
set wr_singlescale
tran 2p 6n 0 {step}
wrdata trace v(rc) v(out)
quit
.endc
.end
"""
    (work / 'reference.cir').write_text(deck)
    trace = work / 'trace'
    trace.unlink(missing_ok=True)
    log = invoke(work, ngspice, '-b', '-n', 'reference.cir')
    require('Using KLU' in log and 'ngspice-47 done' in log, 'expected ngspice 47 with KLU')
    return measurements(trace)


def compare(tag, result, expected, fraction):
    for key, limit in LIMITS.items():
        require(abs(result[key]-expected[key]) <= fraction*limit,
                f'{tag} {key}: {result[key]} vs {expected[key]}')
    require((result['edge'] <= DEADLINE) == (expected['edge'] <= DEADLINE), f'{tag} decision flipped')


def sweep(args, work):
    reader = Passives(args.root)
    for name in gf180.DIGESTS:
        (work / name).write_bytes((args.root / name).read_bytes())
    gf180.files(work)
    bins = {k: sha256(getattr(args, k).read_bytes()).hexdigest() for k in ('mirch', 'ngspice')}
    report = dict(inputs=gf180.DIGESTS, sources=gf180.SOURCES, binaries=bins, limits=LIMITS,
                  deadline_s=DEADLINE, cases={})
    model = work / 'sm141064.ngspice'
    original = model.read_bytes()
    for name, source, corners in cases():
        mos, res, mim, moscap = corners
        deck = reader.circuit(source, mos=mos, res=res, mim=mim, moscap=moscap or 'typical')
        (work / 'receiver.cir').write_text(deck)
        run = json.loads(invoke(work, args.mirch, '--generic', 'receiver.cir'))
        require(run['solve'] == run['status'] == 'ok', f'{name}: {run}')
        result = {}
        for key in LIMITS:
            value = run['results'][key]
            require(value['unit'] == ('s' if key == 'edge' else 'V') and value['status'] == 'ok', value)
            result[key] = value['value']
        row = dict(mos=mos, res=res, mim=mim, moscap=moscap, mirch=result,
                   passed=result['edge'] <= DEADLINE,
                   source_sha256=sha256(source.encode()).hexdigest(), deck_sha256=sha256(deck.encode()).hexdigest())
        model.write_bytes(original)
        row['reference'] = 'original'
        if name == 'poly':
            row['reference'] = 'reordered'
            row['original'] = reference(args.ngspice, work, source, corners, True, diagnostic=True)
            model.write_bytes(reorder_body(original))
            row['reordered_sha256'] = sha256(model.read_bytes()).hexdigest()
        row['coarse'] = reference(args.ngspice, work, source, corners, False)
        row['fine'] = reference(args.ngspice, work, source, corners, True)
        compare(name+' reference', row['coarse'], row['fine'], .5)
        compare(name+' Mirch', result, row['fine'], 1)
        report['cases'][name] = row
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    for exe in ('mirch', 'ngspice'):
        parser.add_argument('--'+exe, type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args()
    args.mirch = args.mirch.resolve()
    args.ngspice = args.ngspice.resolve()
    with TemporaryDirectory() as tmp:
        report = sweep(args, Path(tmp))
    with args.report.open('x') as data:
        json.dump(report, data, allow_nan=False, indent=2)
