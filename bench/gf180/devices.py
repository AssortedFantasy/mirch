"""Optional GF180 device grid. No network access and no edits to the source cache."""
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
from gf180 import require
from passives import Passives, CORNERS, POLY, DIFFUSION, METAL, MIM, MOSCAP

DIODES = ('np_3p3', 'pn_3p3', 'np_6p0', 'pn_6p0', 'nwp_6p0', 'dnwpw', 'dnwps', 'sc_diode')
FAMILIES = POLY + DIFFUSION + METAL + MIM + MOSCAP + DIODES
CASES = [(.52, 5, 5), (.60, 10, 3), (-.5, 12, 12), (-1.5, 1, 3)]


def circuit(temp, voltage, length, width):
    rows = [f'.temp {temp}']
    for i, family in enumerate(FAMILIES):
        rows.append(f'V{i} n{i} 0 {voltage if family in DIODES + MOSCAP else .15} ac 1')
        if family in DIODES:
            rows.append(f'D{i} n{i} 0 {family} area=6p pj=10u')
        else:
            sub = '0 ' if family in POLY+DIFFUSION else ''
            size = f'c_length={length}u c_width={width}u' if family in MIM + MOSCAP else 'r_length=20u r_width=1u'
            rows.append(f'X{i} n{i} 0 {sub}{family} {size}')
    return '\n'.join(rows)+'\n'


def simulate(exe, deck):
    def run(analysis, names):
        text = deck+analysis+'\n'
        for i in range(len(FAMILIES)):
            for prefix, part in names:
                text += f'.measure {prefix}{i} i(V{i}) {part}\n'
        r = subprocess.run([exe,'-'], input=text, capture_output=True, text=True, timeout=20)
        require(r.returncode == 0, r.stderr)
        return {key: item['value'] for key, item in json.loads(r.stdout)['results'].items()}
    dc = run('.op', [('i','')])
    ac = run('.ac freq=1Meg', [('g','real'), ('b','imag')])
    return [(dc[f'i{i}'], ac[f'g{i}'], ac[f'b{i}']) for i in range(len(FAMILIES))]


def reference(work, exe, source, corner):
    sources = ' '.join(f'i(v{i})' for i in range(len(FAMILIES)))
    deck = f"""* GF180 isolated branches
.include 'design.ngspice'
.param sw_stat_global=0 sw_stat_mismatch=0
.lib 'sm141064.ngspice' res_{corner}
.lib 'sm141064.ngspice' mimcap_{corner}
.lib 'sm141064.ngspice' moscap_{corner}
.lib 'sm141064.ngspice' diode_{corner}
{source}
.options gmin=1e-24 abstol=1e-21 vntol=1e-11 reltol=1e-9
.control
set numdgt=17
set wr_singlescale
op
wrdata dc {sources}
ac lin 1 1Meg 1Meg
wrdata ac {sources}
quit
.endc
.end
"""
    (work/'reference.cir').write_text(deck)
    for key in ('dc','ac'):
        (work/key).unlink(missing_ok=True)
    result = subprocess.run([exe,'-b','-n','reference.cir'], cwd=work, text=True, capture_output=True,
                            env=dict(os.environ, OMP_NUM_THREADS='1'), timeout=20)
    log = result.stdout + result.stderr
    require(result.returncode == 0 and 'ngspice-47 done' in log, log[-1500:])
    for warning in re.findall(r'^.*(?:warning:|error:|unrecognized|aborted).*$',log,re.M | re.I):
        require('IKR too small - model effect disabled!' in warning, warning)

    def row(key):
        return list(map(float,(work/key).read_text().split()))[1:]
    dc, ac = row('dc'), row('ac')
    require(len(dc)==len(FAMILIES) and len(ac)==2*len(dc), 'missing reference data')
    return [(value, ac[2*i], ac[2*i+1]) for i,value in enumerate(dc)]


def junction(card, temp, bias, cubic=False):
    """Independent scalar root for the eight pinned cards, away from avalanche."""
    p = gf180.fields(card.splitlines()[-1].split(maxsplit=3)[3])
    p = {k:float(v) for k,v in p.items()}
    if "cjsw" in p:
        p["cjp"] = p.pop("cjsw")
    kq = 1.38064852e-23/1.6021766208e-19 if cubic else 1.380649e-23/1.602176634e-19
    t, t0 = temp+273.15, p['tref']+273.15
    area, edge = 6e-12, 1e-5
    n, nt = p['n'], p.get('ntun',30)
    require('ns' not in p and p.get('vb',p.get('bv'))>8, 'check junction assumptions')

    def thermal(factor, exponent):
        return (t/t0)**(exponent/factor)*math.exp(p['eg']*(1/t0-1/t)/(kq*factor))

    def flow(v):
        # The reference joins a cubic in 1/V below -3 n Vt. Test this
        # explanation for the measured discrepancy in reverse conductance.
        a = kq*t*n
        if cubic and v < -3*a:
            tail = (3*a/(v*math.e))**3
            direct, slope = -1-tail, 3*tail/v
        else:
            direct, slope = math.expm1(v/a), math.exp(v/a)/a
        z = -v/(kq*t*nt)
        tunnel = math.expm1(z)*thermal(nt,p.get('xtitun',3))
        dtunnel = -math.exp(z)*thermal(nt,p.get('xtitun',3))/(kq*t*nt)
        def emission(isat, jt):
            return isat*direct-jt*tunnel, isat*slope-jt*dtunnel
        bottom, gb = emission(p.get('js',p.get('is'))*thermal(n,p['xti']),p.get('jtun',0))
        knee = p['ik'] if bottom>0 else p.get('ikr',0)
        if knee:
            s = math.sqrt(abs(bottom)/knee)
            bottom /= 1+s
            gb *= (1+.5*s)/(1+s)**2
        side, gs = emission(p['jsw']*thermal(1,p['xti']),p.get('jtunsw',0))
        return bottom*area+side*edge, gb*area+gs*edge

    r = p['rs']*(1+p['trs']*(t-t0))/area
    lo, hi = sorted([0., bias])
    for _ in range(64):
        mid = .5*(lo+hi)
        if mid+r*flow(mid)[0] < bias:
            lo = mid
        else:
            hi = mid
    u = .5*(lo+hi)
    current, g = flow(u)
    def capacitance(c, tc, phi, tp, grade):
        ratio = u/(p[phi]-p[tp]*(temp-27))
        base = p[c]*(1+p[tc]*(temp-27))
        return base*(1-min(.5,ratio))**-p[grade]*(1+p[grade]*max(0,2*ratio-1))
    cap = area*capacitance('cj','cta','pb','tpb','mj')+edge*capacitance('cjp','ctp','php','tphp','mjsw')
    y = g+1j*math.tau*1e6*cap
    return -current, -y/(1+r*y)


def check(reader, family, corner, temp, case, measured, ref):
    v,l,w = case
    def match(got, want, rtol, atol=0):
        require(math.isclose(got,want,rel_tol=rtol,abs_tol=atol),
                f'{family} {corner} {temp} C {case} got {got:.17g}, expected {want:.17g}')

    if family in DIODES:
        card = reader.diode(family,corner)
        current, y = junction(card,temp,v)
        match(measured[0],current,2e-8)
        match(measured[1],y.real,2e-8,1e-24)
        match(measured[2],y.imag,2e-8)
        # At reverse bias compare each solver to its own equation.
        # The reference can lose a few aA to its absolute residual.
        reference_i, reference_y = junction(card,temp,v,cubic=True)
        match(ref[0],reference_i,3e-5,2e-17)
        match(abs(complex(*ref[1:])-reference_y),0,0,3e-5*abs(reference_y))
    elif family in MOSCAP:
        cv = reader.device(family, corner, l*1e-6, w*1e-6, bias_v=v, temp_c=temp)
        match(measured[0], 0, 0)
        match(measured[1], 0, 0)
        match(measured[2], -math.tau*1e6*cv['total_F'], 1e-12)
        match(measured[2], ref[2], 1e-9)
    elif family in MIM:
        # The reference adds an artificial conductance. Check the
        # capacitor's quadrature and independently bound physical leakage.
        match(measured[2],ref[2],1e-9)
        r = (1+1.46e-5*(temp-27)-5.55e-8*(temp-27)**2)/(9.51e-10/5*10000*l*w*1e-12)
        g = 1/r if family=='mim_2p0ff' else 0
        match(measured[0],-.15*g,1e-10)
        match(measured[1],-g,1e-10)
    else:
        for got,want in zip(measured,ref,strict=True):
            match(got,want,1e-9,1e-21)
        if family in POLY:
            geometry = reader.device(family,corner,20e-6,1e-6,temp_c=temp)
            match(-.15/measured[0],geometry['total_ohm'],1e-11)


def sweep(args, work):
    reader = Passives(args.root)
    require(set(reader.junctions)==set(DIODES)|{'nwp_3p3'}, 'unreviewed junction list')
    try:
        reader.diode('nwp_3p3','typical')
    except ValueError as error:
        require('nonpositive BV' in str(error),str(error))
    else:
        raise ValueError('accepted nonzero breakdown current at zero bias')
    for name in gf180.DIGESTS:
        (work/name).write_bytes((args.root/name).read_bytes())
    library = work/'sm141064.ngspice'
    raw = library.read_bytes()
    # Preserve the field-order discrepancy. Run a second reference on a
    # temporary copy that moves only r= ahead of l= and w= on poly bodies.
    reordered,count = re.subn(rb'(_body)\s+(l=r_l w=r_w)[ \t]*(\r?\n\+\s*r=[^\r\n]+)',
                               rb'\1\3 \2',raw)
    require(count == len(POLY), 'poly wrapper change')
    records = []
    for corner in CORNERS:
        for temp in (-40,25,125):
            for case in CASES:
                source = circuit(temp,*case)
                measured = simulate(args.mirch,reader.circuit(source,res=corner,mim=corner,moscap=corner,diode=corner))
                library.write_bytes(raw)
                original = reference(work,args.ngspice,source,corner)
                library.write_bytes(reordered)
                control = reference(work,args.ngspice,source,corner)
                for i,family in enumerate(FAMILIES):
                    ref = control[i] if family in POLY else original[i]
                    check(reader,family,corner,temp,case,measured[i],ref)
                    records.append(dict(device=family,corner=corner,temp_C=temp,stimulus=case,
                                        mirch=measured[i],unmodified=original[i],reordered=control[i]))
    return dict(files=gf180.DIGESTS,reordered_sha256=sha256(reordered).hexdigest(),
                binaries={key:sha256(getattr(args,key).read_bytes()).hexdigest() for key in ('mirch','ngspice')},
                stimulus=['diode_moscap_V','cap_length_um','cap_width_um'],columns=['dc_A','real_S','imag_S'],rows=records)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('root', type=Path)
    cli.add_argument('--mirch', type=Path, required=True)
    cli.add_argument('--ngspice', type=Path, required=True)
    cli.add_argument('--report', type=Path, required=True)
    args = cli.parse_args()
    args.ngspice = args.ngspice.resolve()
    with TemporaryDirectory() as tmp:
        data = sweep(args, Path(tmp))
    with args.report.open('x') as handle:
        json.dump(data,handle,allow_nan=False,indent=2)
    print(f"{len(data['rows'])} operating points across {len(FAMILIES)} device families")
