"""Opt-in checks for unmodified SKY130 passive cards, junctions and analog wrappers."""
import argparse
from pathlib import Path
import json
import math
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from bench.pdk import skyanalog

SHEETS = ['sky130_fd_pr__res_generic_'+name for name in
          ('nd','pd','nd__hv','pd__hv','nw','l1','m1','m2','m3','m4','m5','r1')]
CONTACTS = ['mrc'+name for name in ('n','p','p1','l1','via','via2','via3','via4','rdlcon')]
STACK = ['f','d','p1','l1','m1','m2','m3','m4','m5','rdl']
CAPS = ['mc'+upper+lower for i,upper in enumerate(STACK[2:],2)
        for lower in STACK[:i] if upper!='p1' or lower!='d']
DIFF = ['sky130_fd_pr__res_generic_'+d for d in ('nd','pd')]
MIM = ['sky130_fd_pr__cap_mim_m3_'+str(i) for i in (1,2)]
NAMES = SHEETS + CONTACTS + CAPS + DIFF + MIM + [skyanalog.PNP]
HZ = 5e8


def fixture(geometry, temp, raw):
    """Geometry in microns in the upstream library. The SI export takes metres."""
    w,l = geometry
    units = '' if raw else 'u'
    shape = f'w={w}{units} l={l}{units}'
    lines = [f'.temp {temp}','Vwell well 0 1.8']
    for i,name in enumerate(NAMES):
        x = i>=len(SHEETS)+len(CONTACTS)+len(CAPS)
        node = 'n'+str(i)
        lines.append(f'V{i} {node} 0 {.68 if name==skyanalog.PNP else .18} ac 1')
        if name==skyanalog.PNP:
            device = f'X{i} 0 0 {node} 0 {name}'
        else:
            kind = 'X' if x else 'C' if name in CAPS else 'R'
            body = (' 0' if name==DIFF[0] else ' well') if x and name in DIFF else ''
            size = '' if name in CONTACTS else ' '+shape
            device = f'{kind}{i} {node} 0{body} {name}{size}'
        lines.append(device)
    return '\n'.join(lines)+'\n'


def reference_header(cache, section):
    active = section if section in skyanalog.sky.CORNERS else 'tt'
    res,cap,_ = skyanalog.RC.get(section,skyanalog.RC['tt'])
    files = [f'models/corners/{active}/nonfet.spice',
             f'models/r+c/res_{res}__cap_{cap}.spice',
             f'models/r+c/res_{res}__cap_{cap}__lin.spice',
             'models/capacitors/sky130_fd_pr__model__cap_mim.model.spice',
             skyanalog.BIPOLAR[3:],
             'cells/diode_pw2nd_05v5/sky130_fd_pr__diode_pw2nd_05v5.model.spice',
             'models/parasitics/sky130_fd_pr__model__parasitic__diode_ps2nw.model.spice']
    return '* SKY130 original cards\n.option scale=1u\n'+''.join(
        f".include '{cache/'pr'/name}'\n" for name in files)


def reference(exe, work, header, case):
    v = ' '.join(f'i(V{i})' for i in range(len(NAMES)))
    deck = header+fixture(*case,raw=True)+f"""
.options reltol=1e-9 abstol=1e-16 vntol=1e-10 gmin=1e-23
.control
set numdgt=17
set wr_singlescale
op
wrdata dc {v}
ac lin 1 {HZ} {HZ}
wrdata ac {v}
quit
.endc
.end
"""
    (work/'reference.cir').write_text(deck)
    for name in ('dc','ac'):
        (work/name).unlink(missing_ok=True)
    p = subprocess.run([exe,'-b','-n','reference.cir'],cwd=work,text=True,capture_output=True,timeout=25)
    assert not p.returncode and 'ngspice-47 done' in p.stdout,(p.stderr[-850:],p.stdout[-200:])
    for line in p.stderr.splitlines():
        assert not line or re.fullmatch(r'Warning: sky130_fd_pr__\w+: IKR too small - model effect disabled!',line),line
    dc = list(map(float,(work/'dc').read_text().split()[1:]))
    hz,*signal = map(float,(work/'ac').read_text().split())
    assert hz == HZ and len(dc) == len(NAMES) and len(signal) == len(dc)*2
    return list(zip(dc,signal[::2],signal[1::2],strict=True))


def measured(exe, library, case):
    def run(analysis,probes):
        deck = library+fixture(*case,raw=False)+analysis+'\n'
        deck += ''.join(f'.measure {p}{i} i(V{i}) {which}\n'
                        for i in range(len(NAMES)) for p,which in probes)
        proc = subprocess.run([exe,'-'],input=deck,text=True,capture_output=True,timeout=20)
        assert not proc.returncode,proc.stderr[:500]
        return json.loads(proc.stdout)['results']
    dc = run('.op',[('i','')])
    ac = run(f'.ac freq={HZ}',[('g','real'),('b','imag')])
    return [(dc[f'i{i}']['value'],ac[f'g{i}']['value'],ac[f'b{i}']['value']) for i in range(len(NAMES))]


def validate_grid(args, work):
    """Use the native deck with the original geometry on the reference side."""
    count = 0
    worst = 0
    for section in skyanalog.CORNERS:
        cards, _ = skyanalog.library(args.cache,section)
        ref = reference_header(args.cache.resolve(),section)
        for temp in (-40,27,125):
            for dims in ((1.1,32),(16,3.2)):
                case = dims,temp
                actual = measured(args.exe,cards,case)
                expected = reference(args.ngspice.resolve(),work,ref,case)
                for i,(name,a,b) in enumerate(zip(NAMES,actual,expected,strict=True)):
                    # Diffusion wrappers include reverse-biased junctions
                    # and the PNP has a bias-dependent base resistance.
                    junction = name == skyanalog.PNP or (i >= len(SHEETS) and name in DIFF)
                    limit = 1e-6 if junction else 1e-11
                    for label,v,r in [('dc',a[0],b[0]),('ac',complex(*a[1:]),complex(*b[1:]))]:
                        if label=='dc' and (name in CAPS or name in MIM):
                            assert v==0 and abs(r)<1e-14,(name,v,r)
                            continue
                        assert abs(v-r)<=limit*abs(r), (section,case,name,label,v,r)
                        worst = max(worst,abs(v-r)/abs(r))
                    count += 1
    print(f'{count} SKY130 device checks, worst relative error {worst:.4g}')


def sample(p, width, hold_width=20e-6, temp=25):
    # Use original corner constants without the generated model cards.
    def thermal(name, reference):
        dt = temp-reference
        return 1 + dt*(p['tc1r'+name]+p['tc2r'+name]*dt)

    wire = p['rm1']*240e-6/(width+p['m1_dw']+p['tol_m1'])*thermal('m1',30)
    lead = (.5*p['cm1f']*width*240e-6+p['cm1fsw']*(width+240e-6))
    wc = hold_width*1e6+(p['m3_dw']+p['tol_m3'])*1e6
    lc = 18+(p['m3_dw']+p['tol_m3'])*1e6
    plate = p['camimc']*wc*lc+2*p['cpmimc']*(wc+lc)
    series = (p['rm3']*lc/wc*thermal('m3',27)
              + p['rcvia3']*.56**2/(wc*lc)*thermal('via3',27))

    # H(s) = (1 + b*s) / (1 + d1*s + d2*s^2 + d3*s^3)
    # Eliminate both plate terminals and the driven end of the wire.
    a, b = 50*lead, series*plate
    d1 = a+b+(wire+50)*(lead+plate)
    d2 = a*b+(wire+50)*lead*b+a*wire*(lead+plate)
    d3 = a*wire*lead*b
    def cubic(t):
        return ((t-d1)*t+d2)*t-d3
    def root(left, right):
        assert cubic(left)*cubic(right)<0
        for _ in range(80):
            mid = (left+right)/2
            if cubic(left)*cubic(mid)>0:
                left = mid
            else:
                right = mid
        return (left+right)/2
    h = math.sqrt(d1*d1-3*d2)
    points = [0,d2/(d1+h),(d1+h)/3,d1]
    poles = [root(l,r) for l,r in zip(points,points[1:])]
    # Average the step response over the 50 ps ramp. At 1025 ps
    # the last contribution is 475 ps old and the first is 525 ps old.
    remaining = 0
    for t in poles:
        residue = (1-b/t)/math.prod(1-u/t for u in poles if u!=t)
        remaining += residue*math.exp(-475e-12/t)*(-math.expm1(-50e-12/t))*t/50e-12
    return 1.8*(1-remaining)


def checked(args, work):
    def run(*command):
        p = subprocess.run([args.exe,*command],text=True,capture_output=True,timeout=50)
        assert not p.returncode,p.stderr[:500]
        return json.loads(p.stdout)

    project = work/'project'
    args_cache = ['--cache',args.cache,'--json']
    lock = run('pdk','init','sky130',project,'--analog-only','--all-corners',*args_cache)
    assert lock['analog_only'] and lock['sections']==list(skyanalog.CORNERS)
    assert not any('.pm3.' in name for name in lock['inputs_sha256'])
    assert run('pdk','verify',project,*args_cache)==lock
    path = project/'settle.mi'
    single = work/'single'
    hh = run('pdk','init','sky130',single,'--analog-only','--corner','hh',*args_cache)
    assert 'sections' not in hh and hh['engine']=='core'
    lib = (project/'process.lib').read_bytes()
    assert lib.split(b'.lib HH\n')[1].split(b'.endl HH')[0]==(single/'process.inc').read_bytes()
    assert run(single/'settle.mi')['results']==run(path,'fab.section=hh')['results']
    for section in skyanalog.RC:
        _,p,pins = skyanalog.sources(args.cache,section,False)
        assert pins.items()<=lock['inputs_sha256'].items()
        corner = 'fab.section='+section
        for nm in ([240,284,285] if section=='hh' else [240]):
            actual = run(path,corner,f'width={nm}nm')['results']['sample']['value']
            predicted = sample(p,nm*1e-9)
            assert abs(actual-predicted)<2e-6,(section,nm,actual,predicted)
            assert (actual>=1.71)==(section!='hh' or nm>=285),(section,nm,actual)
        if section=='hh':
            # Perturb the pole calculation, never the solver under test.
            dw = 1e-11
            for field,slope in [
                ('width',(sample(p,240e-9+dw)-sample(p,240e-9-dw))/(2*dw)),
                ('hold.w',(sample(p,240e-9,20e-6+dw)-sample(p,240e-9,20e-6-dw))/(2*dw)),
            ]:
                gradient = run('sensitivity',path,corner,'--wrt',field,'--json')
                actual = gradient['results']['sample']['derivatives'][field]
                assert math.isclose(actual,slope,rel_tol=1e-5),(field,actual,slope)

    if args.mos:
        # The same mixed library can serve a checked component, a bare
        # model, and the MOS inverter without renaming any of them.
        mixed = work/'mixed'
        combo = run('pdk','init','sky130',mixed,'--analog','--all-corners',*args_cache)
        assert combo['analog'] and run('pdk','verify',mixed,*args_cache)==combo
        assert lock['inputs_sha256'].items()<=combo['inputs_sha256'].items()
        (mixed/'settle.mi').write_text(path.read_text())
        assert run(mixed/'settle.mi')['results']==run(path)['results']
        inverter = mixed/'inverter.mi'
        tt = run(inverter)['results']
        for corner in ('ll','lh','hl','hh'):
            assert run(inverter,'process.section='+corner)['results']==tt

    # The pinned poly subcircuit uses an S designator on its resistor.
    # Check the intended deterministic sheet equation independently.
    path.write_text("""components fab from "process.lib" section tt
net poly
source = V(poly,0,100mV)
load = fab.sky130_fd_pr__res_generic_po(r0=poly,r1=0,w=1um,l=20um)
dc = op(temperature=303.15K)
flow = dc.i(source)
""")
    for section in skyanalog.CORNERS:
        _,p,_ = skyanalog.sources(args.cache,section,False)
        actual = run(path,'fab.section='+section)['results']['flow']['value']
        expected = -.1*(1e-6+p['poly_dw']+p['tol_poly'])/(p['rp1']*20e-6)
        assert math.isclose(actual,expected,rel_tol=1e-10),(section,actual,expected)
    print('Verified offline regeneration, poly resistance, 500 ps settling and two gradients')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe',type=Path)
    parser.add_argument('cache',type=Path)
    parser.add_argument('--mos',action='store_true',help='also check the combined BSIM4 and analog library')
    parser.add_argument('--ngspice',type=Path,help='run the full device grid against ngspice 47')
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        checked(args,Path(work))
        if args.ngspice:
            validate_grid(args,Path(work))
