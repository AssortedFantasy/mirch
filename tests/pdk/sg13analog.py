"""Exercise the pinned SG13G2 wrappers. Optional ngspice 47 uses the original X calls."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from bench.ihp import analog, r3


def original(raw, section):
    def selected(file,section):
        return re.search(r'(?ims)^\.lib\s+'+section+r'\s*$([\s\S]+?)^\.endl',raw[file])[1].split('.include')[0]

    # Keep original ngspice X calls, parameter blocks, model units,
    # .if branches and subcircuit arithmetic on the reference side.
    dio = section if section.startswith('dio_') else 'dio_tt'
    cap = section if section.startswith('cap_') else 'cap_typ'
    bjt = section if section.startswith('hbt_') else 'hbt_typ'
    res = section if section.startswith('res_') else 'res_typ'
    return ('* Analog device grid\n'+selected('cornerDIO.lib',dio)+
            selected('cornerCAP.lib',cap)+selected('cornerHBT.lib',bjt)+
            selected('cornerRES.lib',res)+
            raw['diodes.lib']+'\n'+raw['sg13g2_dschottky_nbl1_mod.lib']+'\n'+
            '.param ccb0'+raw['sg13g2_hbt_mod.lib'].split('.param ccb0',1)[1]+'\n'+
            '.model cmim_core '+raw['capacitors_mod.lib'].split('.model cmim_core ',1)[1]+'\n'+
            raw['resistors_mod.lib']+'\n')


def fixture(temp,large,reverse):
    names = []
    lines = [f'.temp {temp}']

    def part(name, v, pins, size):
        j = len(names)
        names.append(name)
        lines.extend([f'V{j} n{j} 0 {v} ac 1',f'X{j} {pins.replace("@","n"+str(j))} {name} {size}'])

    for d in ('dantenna','dpantenna'):
        part(d,-2 if reverse else .53,'@ 0','w=3u l=5u' if large else '')
    part('schottky_nbl1',-.7 if reverse else .31,'@ 0 0','w=.5u l=1.2u nx=2 ny=3' if large else '')
    part('pnpMPA',.47 if reverse else .68,'0 0 @','a=4p ac=23p' if large else '')
    part('cap_cmim',.35,'@ 0','w=22u l=37u' if large else '')
    part('cap_rfcmim',.35,'@ 0 0','w=22u l=37u wfeed=3u' if large else '')
    for d in ('rsil','rhigh','rppd'):
        stripe = 'w=1.1u l=12u m=2' if large else 'w=.8u l=3.2u'
        if large and d!='rsil':
            stripe += ' b=2'
        if reverse:
            stripe += ' trise=8 sw_et=1'
        if not large and reverse:
            stripe += ' postsim=1'
        part(d,.12,'@ 0 0',stripe)
    return names, '\n'.join(lines)+'\n'


def ngspice(ref, work, source, command, outputs):
    deck = work/'ng.cir'
    deck.write_text(source+'''
.options reltol=1e-10 abstol=1e-20 gmin=1e-27 vntol=1e-11
.control
pre_osdi ./r3.osdi
set numdgt=17
set wr_singlescale
'''+command+'\nquit\n.endc\n.end\n')
    for name in outputs:
        (work/name).unlink(missing_ok=True)
    result = subprocess.run([ref,'-b','-n',deck],cwd=work,capture_output=True,text=True,timeout=30)
    errors = r'(?im)^.*(?:warning:|error:|unknown parameter|aborted|timestep too small).*$'
    issue = re.search(errors,result.stderr+result.stdout)
    assert not result.returncode and not issue and 'ngspice-47 done' in result.stdout,(
        issue[0] if issue else result.returncode, result.stderr[-800:],result.stdout[-300:])


def reference(ref, work, source, n, hz):
    probes = ' '.join(f'i(V{k})' for k in range(n))
    ngspice(ref,work,source,f'''
op
wrdata dc {probes}
ac lin 1 {hz} {hz}
wrdata ac {probes}''',('dc','ac'))
    dc = list(map(float,(work/'dc').read_text().split()))[1:]
    f,*values = map(float,(work/'ac').read_text().split())
    assert len(dc)==n and len(values)==2*n and f==hz
    return [(v,complex(values[2*k],values[2*k+1])) for k,v in enumerate(dc)]

def measure(exe,module,library,fixture,n,hz):
    def solve(analysis,metrics):
        deck = library+fixture+analysis+'\n'+''.join(f'.measure {p}{j} i(V{j}) {mode}\n' for p,mode in metrics for j in range(n))
        result=subprocess.run([exe,'--osdi',module,'-'],input=deck,capture_output=True,text=True,timeout=20)
        assert not result.returncode,result.stderr[-600:]
        return {k:v['value'] for k,v in json.loads(result.stdout)['results'].items()}
    dc = solve('.op',[('d','')])
    ac = solve(f'.ac freq={hz}',[('g','real'),('b','imag')])
    return [(dc['d'+str(j)],complex(ac['g'+str(j)],ac['b'+str(j)])) for j in range(n)]


def grid(args, work, raw, module):
    # Field comparisons at the rounded reference floor need absolute
    # bounds too. Compare full complex current, including its sign.
    rel = {'dantenna':3e-5, 'dpantenna':8e-6, 'pnpMPA':2e-6, 'schottky_nbl1':4e-4}
    count = 0
    for corner in (*analog.CORNERS,*r3.CORNERS):
        forms = original(raw,corner)
        library = analog.library(raw,corner,True)
        for temp in (-40,27,125):
            for large in (False,True):
                for reverse in (False,True):
                    names,case = fixture(temp,large,reverse)
                    hz = 10e9 if reverse else 50e6
                    truth = reference(args.ngspice,work,forms+case,len(names),hz)
                    ours = measure(args.exe,module,library,case,len(names),hz)
                    for name,a,b in zip(names,ours,truth,strict=True):
                        for mode,v,r in zip(('dc','ac'),a,b,strict=True):
                            limit = rel.get(name,2e-10)
                            floor = 3e-17 if name=='pnpMPA' else 1e-19
                            assert abs(v-r)<=floor+limit*abs(r), (corner,temp,large,reverse,name,mode,v,r)
                            count += 1
    assert count==1944


def detector(ref, work, raw, section, temp):
    source = original(raw,section)+f'''
.temp {temp}
Vpad pad 0 pulse(0 450m 1n 50p 50p 5n 20n)
XD pad hold 0 schottky_nbl1 nx=2
XC hold 0 cap_cmim w=10u l=10u
Rload hold 0 100k
.options reltol=1e-8 abstol=1e-16 vntol=1e-10 gmin=1e-20
'''
    ngspice(ref,work,source,'tran 2p 12n 0 2p\nwrdata samples v(hold)',('samples',))
    rows = [tuple(map(float,line.split())) for line in (work/'samples').read_text().splitlines()]

    def value(t):
        for (t0,v0),(t1,v1) in zip(rows,rows[1:]):
            if t0<=t<=t1:
                return v0+(v1-v0)*(t-t0)/(t1-t0)
        raise AssertionError(('missing time',t))

    return [value(6e-9),value(11e-9)]


def checked(args,work):
    def run(*command, deck=None):
        p = subprocess.run([args.exe,*command],input=deck,capture_output=True,text=True,timeout=40)
        assert not p.returncode,(command,p.stderr[:450])
        return json.loads(p.stdout)

    def project(name, *options):
        dest = work/name
        flags = ['--cache',args.cache,'--json']
        lock = run('pdk','init','sg13g2',dest,*options,*flags)
        assert run('pdk','verify',dest,*flags)==lock
        return dest,lock

    core,lock = project('core','--analog-only','--all-corners')
    assert lock['sections']==list(analog.CORNERS) and lock['engine']=='core'
    assert 'avalanche' in lock['normalization']
    assert len(lock['inputs_sha256'])==len(analog.FILES)
    one,_ = project('one','--analog-only','--corner','dio_ff')
    lib = (core/'process.lib').read_bytes()
    assert lib.split(b'.lib DIO_FF\n')[1].split(b'.endl DIO_FF')[0]==(one/'process.inc').read_bytes()
    path = core/'detector.mi'
    assert run(one/path.name)['results']==run(path,'fab.section=dio_ff')['results']
    raw = analog.sources(args.cache,False,bool(args.r3))[0]
    # Independent -40 C reverse plateau. 15 square microns plus
    # 16 microns of perimeter and four corners. Avoid subtracting two
    # nearly equal voltages across each of the series contacts.
    card = analog.library(raw,'tt')+'''
.temp -40
Vn n 0 -2
Vp p 0 -2
Xn n 0 dantenna w=3u l=5u
Xp p 0 dpantenna w=3u l=5u
.op
.measure n i(Vn)
.measure p i(Vp)
'''
    leakage = run('-',deck=card)['results']
    for pin,expected in [('n',1.16709127108532e-19), ('p',7.09825547587546e-20)]:
        assert math.isclose(leakage[pin]['value'],expected,rel_tol=1e-10), leakage

    if args.r3:
        dest,lock = project('heated','--r3','--all-corners','--module',args.r3)
        assert lock['sections']==[*analog.CORNERS,*r3.CORNERS]
        module = dest/'process.osdi'
        sense = dest/'balance.mi'
        sense.write_text((dest/'divider.mi').read_text()+'heat = dc.v(upper.dt)\n')
        cmd = ['--osdi',module,sense]
        cold = run(*cmd,'upper.sw_et=0')['results']
        assert abs(cold['output']['value']-.6)<1e-6 and cold['heat']['value']==0
        for corner,w in [('tt',1),('res_bcs',1.04),('res_wcs',.96)]:
            hot = run(*cmd,'fab.section='+corner)['results']
            v = hot['output']['value']
            power = -(1.2-v)*hot['current']['value']
            conductance = 3e-12+2e-6*2*(3+w)+6e-6*3*w
            assert .601<v<.603 and math.isclose(hot['heat']['value'],power/conductance,rel_tol=2e-8),hot
            # The same length edit reaches the body and both ends.
            # Check with two full rebuilds, including their thermal solves.
            section = 'fab.section='+corner
            jac = run('--osdi',module,'sensitivity',sense,section,'--wrt','upper.l','--json')
            pair = [run(*cmd,section,f'upper.l={l}nm')['results'] for l in (2999.9,3000.1)]
            for key in ('output','current'):
                slope = (pair[1][key]['value']-pair[0][key]['value'])/2e-10
                assert math.isclose(jac['results'][key]['derivatives']['upper.l'],slope,rel_tol=1e-6),jac
        if args.ngspice:
            (work/'r3.osdi').write_bytes(module.read_bytes())
            grid(args,work,raw,module)

    design = path.read_text()
    for temp in (-40,27,125):
        probe = core/'temperature.mi'
        probe.write_text(design.replace('300.15K',f'{temp+273.15}K'))
        values = {}
        for section in ('tt','dio_ss','dio_ff','cap_bcs','cap_wcs'):
            samples = run(probe,'fab.section='+section)['results']
            values[section] = v = [samples[k]['value'] for k in ('charged','retained')]
            assert 0<v[1]<v[0]<.45,v
            if args.ngspice:
                truth = detector(args.ngspice,work,raw,section,temp)
                assert max(abs(a-b) for a,b in zip(v,truth))<8e-6,(temp,section,v,truth)
        assert values['dio_ss'][0]<values['tt'][0]<values['dio_ff'][0]
        assert values['cap_bcs'][1]<values['tt'][1]<values['cap_wcs'][1]

    if args.psp:
        mix,_ = project('mix','--analog','--all-corners','--module',args.psp)
        design = (mix/'inverter.mi').read_text()
        path = mix/'loaded.mi'
        path.write_text(design.replace('load = C(out, 0, 5fF)',
            'components plates from "process.lib" section tt\n'
            'load = plates.cap_cmim(plus=out, minus=0, w=4um, l=4um)'))

        def delay(mos,cap):
            row = run('--osdi',mix/'process.osdi',path,'process.section='+mos,'plates.section='+cap)
            return row['results']['rise_delay']['value']
        typical = delay('tt','tt')
        assert delay('ff','tt')<typical<delay('ss','tt')
        assert delay('tt','cap_bcs')<typical<delay('tt','cap_wcs')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe',type=Path)
    parser.add_argument('cache',type=Path)
    parser.add_argument('--r3',type=Path,help='pinned R3_CMC module')
    parser.add_argument('--psp',type=Path,help='pinned PSP103 module')
    parser.add_argument('--ngspice',type=Path,help='OSDI-enabled ngspice 47 with --r3')
    args = parser.parse_args()
    if args.ngspice:
        if not args.r3:
            parser.error('--ngspice requires --r3')
        args.ngspice = args.ngspice.resolve()
    with TemporaryDirectory() as tmp:
        checked(args,Path(tmp))


if __name__=='__main__':
    main()
