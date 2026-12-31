"""Exercise the same RC process card in native, checked and wrapper bindings."""
import json
import math
from pathlib import Path
import subprocess
import tempfile

CARDS = """.model foil r rsh=100 w=5u l=10u dw=.5u dlr=1u tc1r=1m tnom=25
.model film c di=3.9 thick=50n defw=4u defl=6u cjsw=1n del=.5u
"""
NATIVE = """V1 in 0 1 ac 1
R1 in out foil m=2 scale=1.5
C1 out 0 film m=3
R2 out 0 100
.temp 125
"""
TYPED = """models fab from "rc.lib"
net inn, out
feed = V(inn, 0, 1V, ac=1V)
res = R(inn, out, model=fab.foil, w=5um, m=2, scale=1.5)
cap = C(out, 0, model=fab.film, l=6um, m=3)
load = R(out, 0, 100Ohm)
bias = op(temperature=398.15K)
vout = bias.v(out)
"""
OP = ".op\n.measure vout v(out)\n"
FREQ = 3e10
AC = ".ac freq=30G\n.measure vout v(out) mag\n"
R = 100*8/4*1.1*1.5/2
COX = 3.9*8.8541878128e-12/50e-9
C = (COX*3e-6*5e-6+1e-9*16e-6)*3


def check(run, close, binary):
    deck = CARDS+NATIVE+OP
    _, r, c, _ = run(deck,"--inspect")["devices"]
    close(r["value"],R)
    close(c["value"],C)
    close(r["effective_w"],4e-6)
    close(c["effective_l"],5e-6)
    close(run(deck)["results"]["vout"]["value"], 100/(100+R))
    fixed = ".model x RES res=3k\n.model y CAP cap=4p\nR1 n 0 x\nC1 n 0 y\n.op\n"
    a,b = run(fixed,"--inspect")["devices"]
    close(a["value"],3e3)
    close(b["value"],4e-12)
    for orig, new, code in [("l=10u","l=0","E_RANGE"),("w=5u","defw=5u w=5u","E_DUPLICATE"),
                            ("del=.5u","del=.5u short=.5u","E_MODEL"),("thick=50n","","E_MODEL"),
                            ("di=3.9","cj=5p","E_MODEL"),(" m=2"," m=0","E_RANGE"),
                            ("scale=1.5","scale=-1","E_RANGE"),("m=3","m=0","E_RANGE"),
                            ("l=10u","l=2u","E_RANGE"),("w=5u","w=1u","E_RANGE")]:
        run(deck.replace(orig,new),"--inspect",code=code)

    def slope(src, field):
        result = run(src,"sensitivity","--json","--wrt",field)
        return result["results"]["vout"]["derivatives"][field]

    dv = -100/(100+R)**2
    for field, dr in [("w",-R/4e-6),("l",R/8e-6),("tc1",R*100/1.1),("scale",R/1.5),("m",-R/2)]:
        close(slope(deck,"R1."+field),dv*dr)
    close(slope(deck.replace(" m=2"," m=1"),"R1.m"),100*2*R/(100+2*R)**2)
    x = math.tau*FREQ*R
    gain = 1/math.hypot(1+R/100,x*C)
    ac = CARDS+NATIVE+AC
    close(run(ac)["results"]["vout"]["value"],gain)
    for field, dc in [("l",3*(3e-6*COX+2e-9)), ("w",3*(5e-6*COX+2e-9)),("m",C/3)]:
        close(slope(ac,"C1."+field), -gain**3*x*x*C*dc)

    # Independent thermal and flicker spectra add, including non-unit AF.
    noisy = """.model poly r rsh=500 l=2u w=1u kf=1e-18 af=1.7
R1 top 0 poly m=3
I1 0 top 1m ac 1
.ac freq=10k
.measure gain v(top) mag
"""
    copies = noisy.replace(" m=3","\nR2 top 0 poly\nR3 top 0 poly")
    def noise(text):
        report = run(text,"noise","--input","I1","--contributors")
        return report["results"]["gain"]["points"][0]["input_psd"]
    close(noise(noisy),noise(copies))
    close(noise(noisy),3*(4*1.380649e-23*300.15/1000+1e-18*(1e-3/3)**1.7/2e-12/1e4))

    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"filter.mi"
        library = path.with_name("rc.lib")
        library.write_text(CARDS)
        path.write_text(TYPED)
        def solve(*args):
            return json.loads(subprocess.check_output([binary,*args,path],text=True,timeout=10))["results"]["vout"]
        close(solve()["value"],100/(100+R))
        close(solve("sensitivity","--json","--wrt","res.w")["derivatives"]["res.w"],-dv*R/4e-6)
        edits = ["","bias.temperature=298.15K","res.w=1um","res.m=4","res.w=0.1V","","cap.l=1um",""]
        cmds = "".join(f'c{i} "{path if not i else "-"}" {edit}\n' for i, edit in enumerate(edits))
        batch = subprocess.run([binary,"--stream","--reuse"], input=cmds, text=True, capture_output=True,timeout=10)
        assert batch.returncode==1, (batch.stdout,batch.stderr)
        for e,r in zip(map(json.loads,batch.stdout.splitlines()),[R,150,None,R/2,None,R,None,R], strict=True):
            if r is None:
                assert e["solve"]=="not_run" and e["error"]["code"] in ("E_UNIT","E_RANGE"), e
            else:
                close(e["results"]["vout"]["value"],100/(100+r))
        path.write_text(TYPED.replace("op(","ac(freq=30GHz, ").replace("bias.v(out)","mag(bias.v(out))"))
        close(solve()["value"],gain)
        grad = solve("sensitivity","--json","--wrt","cap.l")["derivatives"]
        close(grad["cap.l"],-gain**3*x*x*C*3*(3e-6*COX+2e-9))

        # A scoped card shadows the global one. The same width controls R
        # and C through independent native unit conversions.
        library.write_text(""".model foil R r=5
.model film c cj=1m cjsw=1n
.subckt tap ip out w=5 l=10
.model foil r rsh=100 dw=.5u dlr=1u tc1r=1m tnom=25
R1 ip out foil w={w} l={l} m=2 scale=1.5
C1 out 0 film w={w} l={l} m=3
.ends
""")
        typed = path.read_text().splitlines()
        typed[0] = 'components fab from "rc.lib" spice scale 1um'
        typed[3:5] = ['pair = fab.tap(ip=inn, out=out)']
        path.write_text("\n".join(typed)+"\n")
        grad = solve("sensitivity","--json","--wrt","pair.w")["derivatives"]
        cap = 3*(1e-3*50e-12+1e-9*30e-6)
        y = 1+R/100+1j*x*cap
        dr = -R/4e-6
        dy = dr/100+1j*math.tau*FREQ*(dr*cap+R*3*(1e-3*10e-6+2e-9))
        close(solve()["value"],1/abs(y))
        close(grad["pair.w"],-(dy/y).real/abs(y))
