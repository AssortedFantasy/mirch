"""Check deterministic GF180 bipolar wrappers, DC slope and 10 MHz gain."""
import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import gf180
from gf180 import fields, require
from passives import CORNERS, NPN, PNP, Passives, model


FAMILIES = PNP + NPN
PINS = ['V'+port+str(i) for i, family in enumerate(FAMILIES)
        for port in ('cb' if family in PNP else 'cbs')]
DELTA = .00025


def branches(vc, vb, tag='', offset=0):
    """Apply the same signed voltage perturbation to both polarities."""
    lines = []
    for i, family in enumerate(FAMILIES):
        n = f'{i}{tag}'
        s = -1 if family in PNP else 1
        lines.extend([f'Vc{n} c{n} 0 {s*vc}', f'Vb{n} b{n} 0 {s*vb+offset} ac 1'])
        if family in NPN:
            lines.append(f'Vs{n} s{n} 0 -.3')
        sub = f's{n} ' if family in NPN else ''
        lines.append(f'X{n} c{n} b{n} 0 {sub}{family}')
    return '\n'.join(lines)+'\n'


def reference(work, exe, source, corner, vc, vb):
    # Perturb duplicate branches in the unmodified foundry library.
    # A five-point slope suppresses truncation error while moving
    # far enough to resolve weak currents above the DC residual.
    probes = ' '.join(f'i({v})' for v in PINS)
    offsets = dict(p=1,m=-1,pp=2,mm=-2)
    probes_at = ''.join(branches(vc,vb,k,v*DELTA) for k,v in offsets.items())
    with_offsets = ' '.join(f'i({v}{tag})' for tag in offsets for v in PINS)
    conductance = ' '.join(f'@q.x{i}.q0[gx]' for i in range(len(FAMILIES)))
    deck = f"""* GF180 bipolar terminal currents
.include 'design.ngspice'
.param sw_stat_global=0 sw_stat_mismatch=0
.lib 'sm141064.ngspice' bjt_{corner}
{source}{probes_at}
.options reltol=1e-9 gmin=1e-24 abstol=1e-16 vntol=1e-10
.control
set numdgt=17
set wr_singlescale
op
wrdata dc {probes} {with_offsets}
wrdata gx {conductance}
ac lin 1 10Meg 10Meg
wrdata ac {probes}
quit
.endc
.end
"""
    (work/'reference.cir').write_text(deck)
    for name in ('dc','gx','ac'):
        (work/name).unlink(missing_ok=True)
    r = subprocess.run([exe,'-n','-b','reference.cir'],cwd=work,capture_output=True,
                       text=True,timeout=20,env=dict(os.environ,OMP_NUM_THREADS='1'))
    log = r.stdout + r.stderr
    ignored = re.findall(r'unrecognized parameter \((\w+)\) - ignored', log)
    require(not r.returncode and not re.search(r'error|failed|singular|stepping',log,re.I)
            and set(ignored) <= {'cbep','cbcp','ccsp'}
            and log.count('ignored') == len(ignored)
            and all('Model issue on line' in line for line in log.splitlines()
                    if 'warning' in line.lower()),f"{corner} VCE={vc} VBE={vb} {log[-1200:]}")

    def read(name, count):
        numbers = list(map(float,(work/name).read_text().split()))
        require(len(numbers)==count+1 and all(map(math.isfinite,numbers)),f'invalid {name} data')
        if name=='ac':
            require(numbers[0]==1e7,'wrong AC frequency')
        return numbers[1:]
    n = len(PINS)
    currents = read('dc',5*n)
    slopes = [(8*(p-m)-(pp-mm))/(12*DELTA)
              for p,m,pp,mm in zip(*(currents[k*n:(k+1)*n] for k in range(1,5)),strict=True)]
    gx = dict(zip(FAMILIES,read('gx',len(FAMILIES)),strict=True))
    return currents[:n], slopes, read('ac',2*n), gx, set(ignored)


def freeze(native, gx):
    """Use ngspice's reported DC contact conductance as a constant in AC."""
    def fixed(line):
        if not line.startswith('.model '):
            return line
        _, family, kind, tail = line.split(maxsplit=3)
        p = fields(tail)
        require(all(float(p.get(k,0)) == 0 for k in ('cbep','cbcp','ccsp','trb1','trb2')),
                f'{family} changed parasitics or base temperature law')
        p.pop('rbm')
        p.pop('irb',None)
        p['rb'] = 1/gx[family]
        return model(family,kind,p)
    return '\n'.join(map(fixed,native.splitlines()))+'\n'


def measure(exe, native, frequency=None):
    parts = ('real','imag') if frequency else ('',)
    deck = native + (f'.ac freq={frequency}\n' if frequency else '.op\n')
    deck += ''.join(f'.measure {v}{part} i({v}) {part}\n' for v in PINS for part in parts)
    r = subprocess.run([exe,'-'],input=deck,capture_output=True,text=True,timeout=20)
    require(not r.returncode,r.stderr)
    result = json.loads(r.stdout)['results']
    values = [result[v+p]['value'] for v in PINS for p in parts]
    require(all(map(math.isfinite,values)),'nonfinite response')
    return values


def sweep(args, work):
    for name in gf180.DIGESTS:
        (work/name).write_bytes((args.root/name).read_bytes())
    reader = Passives(work)
    records, warnings = [], set()
    for temp in (-40,25,125):
        for corner in CORNERS:
            for vc, v25 in [(1.2,.60),(1.2,.745),(1.2,.89),(.12,.79)]:
                vb = v25-.0017*(temp-25)
                source = f'.temp {temp}\n'+branches(vc,vb)
                native = reader.circuit(source,bjt=corner)
                currents, slopes, ac, gx, ignored = reference(work,args.ngspice,source,corner,vc,vb)
                warnings.update(ignored)
                dc = measure(args.mirch,native)
                low = measure(args.mirch,native,1)
                high = measure(args.mirch,native,'10Meg')
                fixed = measure(args.mirch,freeze(native,gx),'10Meg')
                for i, family in enumerate(FAMILIES):
                    row = dict(family=family,temp_C=temp,corner=corner,
                               abs_vce_V=vc,abs_vbe_V=vb,ngspice_gx_S=gx[family])
                    for pin in 'cb' if family in PNP else 'cbs':
                        n = PINS.index(f'V{pin}{i}')
                        both = slice(2*n,2*n+2)
                        a, b = complex(*fixed[both]), complex(*ac[both])
                        key = f'{family} {corner} {temp} C {vc} V {vb} V {pin}'
                        if pin!='s':
                            require(math.isclose(dc[n],currents[n],rel_tol=1e-6,abs_tol=1e-18),
                                    f'{key} DC {dc[n]} vs {currents[n]} A')
                            require(math.isclose(low[2*n],slopes[n],rel_tol=2e-6,abs_tol=1e-17),
                                    f'{key} slope {low[2*n]} vs {slopes[n]} S')
                        require(abs(a-b)<=2e-7*abs(b)+1e-21,f'{key} frozen AC {a} vs {b} S')
                        row[pin] = dict(mirch_dc_A=dc[n], ngspice_dc_A=currents[n],
                                        mirch_1Hz_real_S=low[2*n], ngspice_dc_slope_S=slopes[n],
                                        mirch_10MHz_S=high[both], mirch_frozen_S=fixed[both],
                                        ngspice_10MHz_S=ac[both])
                    records.append(row)
    return dict(files=gf180.DIGESTS, ngspice_ignored_zero_fields=sorted(warnings),
                binaries={key:sha256(getattr(args,key).read_bytes()).hexdigest() for key in ('mirch','ngspice')},
                current='into voltage source',complex_order=['real','imag'],delta_V=DELTA,rows=records)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('root', type=Path)
    cli.add_argument('--mirch', type=Path, required=True)
    cli.add_argument('--ngspice', type=Path, required=True)
    cli.add_argument('--report', type=Path, required=True)
    args = cli.parse_args()
    args.ngspice = args.ngspice.resolve()
    with TemporaryDirectory() as tmp:
        data = sweep(args,Path(tmp))
    with args.report.open('x') as handle:
        json.dump(data,handle,allow_nan=False,indent=2)
    print(f"{len(data['rows'])} operating points across {len(FAMILIES)} bipolar families")
