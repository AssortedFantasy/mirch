"""Independent DC, charge, AC, thermal noise and geometry checks for foundry junctions."""

import math
from pathlib import Path
import tempfile

Q, K = 1.602176634e-19, 1.380649e-23
KQ = K/Q
AREA, EDGE = 6e-12, 10e-6
MODEL = ".model pn D level=3 is=1u jsw=1p n=1.2"
SHAPE = "area=6p pj=10u"
DC = "Vd n 0 .5\nD1 n 0 pn {shape}\n.op\n.measure i i(Vd)\n"


def near(actual, target, tol=2e-10):
    assert math.isclose(actual, target, rel_tol=tol), (actual, target)


def bias(run):
    deck = MODEL+"\n"+DC.format(shape=SHAPE)
    density = math.expm1(.5/(1.2*KQ*300.15))
    i = (AREA*1e-6+EDGE*1e-12)*density
    for shape, factor in [(SHAPE,1), ("6p perim=10u m=3",3), ("w=2u l=3u m=3",3),
                          ("w=1u l=6u",20/16)]:
        src = MODEL+"\n"+DC.format(shape=shape)
        near(-run("-",text=src)["results"]["i"]["value"], factor*i)
    for field, slope in [("m", i), ("area",1e-6*density), ("pj",1e-12*density)]:
        name = "D1."+field
        row = run("sensitivity","--json","-","--wrt",name,text=deck)
        near(-row["results"]["i"]["derivatives"][name], slope)
    # The one-sided slopes at zero perimeter and zero density survive
    # the overflow guards on inactive exponential paths.
    for field, src, slope in [
        ("pj",deck.replace(SHAPE,"area=6p"),1e-12*density),
        ("pj",deck.replace(SHAPE,"area=6p").replace("n=1.2","n=1.2 ikp=1u"),
         1e-12*density/(1+math.sqrt(1e-12*density/1e-6))),
        ("jsw",deck.replace("jsw=1p","jsw=0"),EDGE*density),
        ("jtun",deck,-AREA*math.expm1(-.5/(30*KQ*300.15)))]:
        name = "D1."+field
        row = run("sensitivity","--json","-","--wrt",name,text=src)
        near(-row["results"]["i"]["derivatives"][name], slope)
    src = ".param mask=6p\n"+deck.replace("area=6p","area={mask}")
    row = run("sensitivity","--json","-","--wrt","mask",text=src)
    near(-row["results"]["i"]["derivatives"]["mask"],1e-6*density)
    near(row["derivative_scope"]["binding"]["field_derivatives"]["D1.area"],1.)

    # Independent bottom and edge emission factors, tunneling and knee.
    for v in (-.35, .51):
        src = deck.replace(".5\n",f"{v}\n").replace("n=1.2","n=1.2 ns=1.5 ik=20 jtun=2u jtunsw=1p ntun=8")
        vt = KQ*300.15
        j = 1e-6*math.expm1(v/(1.2*vt))-2e-6*math.expm1(-v/(8*vt))
        side = 1e-12*(math.expm1(v/(1.5*vt))-math.expm1(-v/(8*vt)))
        near(-run("-",text=src)["results"]["i"]["value"],
             AREA*j/(1+math.sqrt(max(0,j)/20))+EDGE*side)
    # A level 1 diode promoted by a unit geometry must keep the net IBV.
    for size in ("","area=1 m=1"):
        src = ".model pn d is=1u bv=2 ibv=2u\n"+DC.format(shape=size).replace(".5\n","-2\n")
        near(run("-",text=src)["results"]["i"]["value"],2e-6)


def storage(run):
    # The entire displacement current is known even above each FC join.
    src = """.model pn d level=3 is=1e-24 cj=1m pb=.7 mj=.5 fc=.4 cjp=1n php=.55 mjsw=.3 fcs=.6
+ tlevc=1 cta=.001 ctp=.002 tpb=.001 tphp=.0005 xw=-.1u xom=1000 xp=.1u xoi=500
D1 n 0 pn w=2.1u l=3.1u wm=1u lm=2u wp=.9u lp=.9u m=2 dtemp=5
.temp 62
"""
    # One physical copy, referenced to 27 C for the linear capacitance law.
    overlap = 3.9*8.8541878128e-12*(2e-12/100e-9+1e-12/50e-9)
    cards = [(AREA*1e-3*1.04,.66,.5,.4),(EDGE*1e-9*1.08,.53,.3,.6)]
    ac = "Vd n 0 {} ac 1\n.ac freq=7Meg\n.measure i i(D1) imag\n"
    row = run("--inspect","-",text=src+ac.format(0))["devices"][0]
    for key, value in zip(("effective_area","effective_pj","bottom_F","sidewall_F","overlap_F"),
                          (AREA,EDGE,cards[0][0],cards[1][0],overlap)):
        near(row[key],2*value)
    assert row["temp"]==67 and row["m"]==2 and row["mj"]==.5, row
    for v in (-1.,0.,.29,.44):
        c = overlap
        for c0, phi, grade, fc in cards:
            c += c0*(1-min(v/phi,fc))**-grade*(1+grade*max(v/phi-fc,0)/(1-fc))
        result = run("-",text=src+ac.format(v))["results"]
        near(result["i"]["value"],2*math.tau*7e6*c)
    integral = 1.44*overlap
    for c0, phi, grade, fc in cards:
        dv = .44-phi*fc
        integral += c0*(phi*((1+1/phi)**(1-grade)-(1-fc)**(1-grade))/(1-grade)
                        +dv*(1-fc)**-grade*(1+.5*grade*dv/(phi*(1-fc))))
    for method in ("bdf","trap","sdirk2"):
        deck = src+f"""Vd n 0 pwl(0 -1 1n -1 3n .44 4n .44)
.tran method={method} to=4n maxstep=2p rtol=1e-6
.measure q i(D1) integral
.measure supply i(Vd) integral
"""
        result = run("-",text=deck)["results"]
        near(result["q"]["value"],2*integral,4e-6)
        near(result["supply"]["value"],-2*integral,4e-6)


def noise(run):
    src = """.model pn d level=3 is=5k jsw=1m cj=.01 cjp=1n rs=6e-10 tnom=60 tlevc=1
D1 n 0 pn area=6p pj=10u m=3 temp=60
Vd n 0 0 ac 1
.ac freq=500Meg
.measure i i(D1) mag
"""
    args = ("--noise","--input","Vd","--contributors","--sampled","-")
    report = run(*args,text=src)
    assert report["local_device_kelvin"] == {"D1":333.15}
    point = report["results"]["i"]["points"][0]
    temp = 333.15
    # Equilibrium noise is 4 k T Re(Y). An extra copy scales Y linearly.
    y = (5e3*AREA+1e-3*EDGE)/(KQ*temp) + 1j*math.tau*5e8*(.01*AREA+1e-9*EDGE)
    near(point["output_psd"],4*K*temp*3*(y/(1+100*y)).real)
    flicker = src.replace("is=5k","is=5k kf=1e-9 af=2").replace("0 0 ac","0 .1 ac")
    one = flicker.replace("m=3","m=1")
    def spectra(deck):
        return run(*args,text=deck)["results"]["i"]["points"][0]["source_output_psd"]
    for a, b in zip(spectra(one),spectra(flicker),strict=True):
        near(3*a,b)
    # No perimeter means no edge law, including in the choice of noise model.
    plain = src.replace("pj=10u","pj=0")
    inactive = plain.replace("jsw","ns=2 jtunsw=5p ikp=1n jsw")
    a, b = (run(*args,text=deck)["results"]["i"]["points"][0] for deck in (plain,inactive))
    near(a["output_psd"],b["output_psd"])
    assert a["source_output_psd"][0] > 0
    run(*args,"--junction-shot","bidirectional",text=src.replace("jsw","ns=2 jsw"),error="E_NOISE_MODEL")


def imports(run):
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"use.mi"
        lib = Path(folder)/"kit.lib"
        lib.write_text(MODEL+"\n.subckt clamp p n w=2 l=3\n"
                       ".model local d level=3 is=1u jsw=1p n=1.2\n"
                       "D1 p n local {w*l} perim={2*(w+l)}\n.ends\n")
        native = run("-",text=MODEL+"\n"+DC.format(shape=SHAPE))["results"]["i"]["value"]
        path.write_text('models kit from "kit.lib"\nnet n\nvd = V(n, 0, .5V)\n'
                        'part = D(n, 0, model=kit.pn, area=6[um^2], pj=10um)\nop1 = op()\ni = op1.i(vd)\n')
        near(run(path)["results"]["i"]["value"],native)
        near(run(path,"part.pj=20um")["results"]["i"]["value"],native*26/16)
        run(path,"part.area=1um",error="E_UNIT")
        run(path,"part.area=0[m^2]",error="E_RANGE")
        grad = run("sensitivity","--json",path,"--wrt","part.pj")
        near(grad["results"]["i"]["derivatives"]["part.pj"],native/16e-6)
        path.write_text('components kit from "kit.lib" spice scale 1um\nnet n\nvd = V(n, 0, .5V)\n'
                        'part = kit.clamp(p=n, n=0)\nop1 = op()\ni = op1.i(vd)\n')
        near(run(path)["results"]["i"]["value"],native)
        near(run(path,"part.w=4um")["results"]["i"]["value"],native*26/16)


def recombination(run):
    # Independent voltage law. Deliberately separate N from NR and
    # use TLEVC=1 so VJ is unchanged as local device temperature moves.
    def current(v, t, isr, nr):
        shift = 1.11*(1/300.15-1/t)/KQ + 3*math.log(t/300.15)
        u = max(v, -3*KQ*t*1.15)
        depletion = ((1-u/.68)**2+.005)**.2
        ideal = 2e-8*math.exp(shift/1.15)*math.expm1(v/(1.15*KQ*t))
        rec = isr*math.exp(shift/nr)*math.expm1(u/(nr*KQ*t))*depletion
        return (ideal+rec)*AREA*3

    for v, temp in [(-1.,-40),(-.04,85),(.285,27),(.69,50)]:
        t = temp + 273.15
        deck = f""".model pn d level=3 is=20n n=1.15 isr=.1 tlevc=1 vj=.68 m=.4 tt=15n
Vd n 0 {v} ac 1
D1 n 0 pn area=6p m=3 temp={temp}
"""
        dc = deck+".op\n.measure i i(D1)\n"
        near(run("-",text=dc)["results"]["i"]["value"],current(v,t,.1,2))
        ac = deck+".ac freq=100Meg\n.measure g i(D1) real\n.measure b i(D1) imag\n"
        row = run("-",text=ac)["results"]
        # The recombination term varies with depletion width. It must
        # use the full product derivative in both G and TT*dI/dV.
        if v>-.5:
            h = 1e-6
            slope = (current(v+h,t,.1,2)-current(v-h,t,.1,2))/(2*h)
            near(row["g"]["value"],slope,1e-8)
            near(row["b"]["value"],math.tau*1e8*15e-9*slope,1e-8)
        for field, expected in [
            ("D1.isr",current(v,t,1,2)-current(v,t,0,2)),
            ("D1.nr",(current(v,t,.1,2.00001)-current(v,t,.1,1.99999))/2e-5),
        ]:
            deriv = run("sensitivity","--json","-","--wrt",field,text=dc)
            near(deriv["results"]["i"]["derivatives"][field],expected,1e-7)

    # The same law also accepts level 1 relative areas and defaults
    # to net-current shot noise, never the one-emitter two-stream law.
    src = """.model pn d is=1f isr=3p nr=1.7
D1 n 0 pn area=2
Vd n 0 .31 ac 1
"""
    expected = run("-",text=src+".op\n.measure i i(D1)\n")["results"]["i"]["value"]
    args = ("--noise","--input","Vd","--contributors","--sampled","-")
    ac = src+".ac freq=1Meg\n.measure i i(Vd) mag\n"
    point = run(*args,text=ac)["results"]["i"]["points"][0]
    near(point["output_psd"],2*Q*expected)
    run(*args,"--junction-shot","bidirectional",text=ac,error="E_NOISE_MODEL")
    for field in ("isr=-1","nr=0"):
        run("-",text=ac.replace("isr=3p nr=1.7",field),error="E_RANGE")


def cold_emission(run):
    # At 17 K a temperature-adjusted 1 nA component has only one or
    # two subnormal bits left before bias restores 91.6 pA. At zero
    # density its slope must survive even though exp(V/VT) overflows.
    t, v = 17., 1.058
    shift = 1.11*(1/300.15-1/t)/KQ + 3*math.log(t/300.15)
    restored = math.exp(shift+v/(KQ*t))
    for field, params in (("isr","nr=1"),("jsw","ns=1"),("jtun","ntun=1"),("jtunsw","ntun=1")):
        sign = -1 if field.startswith("jtun") else 1
        ideal = 1e-12*(math.exp((shift+sign*v/(KQ*t))/2)-math.exp(shift/2))
        slope = sign*restored
        if field=="isr":
            slope *= ((1-v)**2+.005)**.25
        for amount in (0.,1e-9):
            src = f""".model pn D is=1p n=2 {params} {field}={amount} tlevc=1
Vd n 0 {sign*v}
D1 n 0 pn temp=-256.15 pj=1
.op
.measure i i(D1)
"""
            fieldname = "D1."+field
            result = run("sensitivity","--json","-","--wrt",fieldname,text=src)["results"]["i"]
            near(result["value"],ideal+amount*slope)
            near(result["derivatives"][fieldname],slope)


def transit_ramp(run):
    # Prescribed Vj' makes i = J + TT*dJ/dt directly observable even
    # when TT alone stores charge. Put the drive on a floating return.
    def j(v):
        vt = KQ*300.15
        u = max(v,-3*1.15*vt)
        return (20e-15*math.expm1(v/(1.15*vt)) +
                1e-9*math.expm1(u/(2*vt))*((1-u/.68)**2+.005)**.2)
    start, end, dt, tt = -.25,.36,2e-9,30e-9
    count = 16384
    mean = math.fsum(j(start+(end-start)*(k+.5)/count) for k in range(count))/count
    expected = (j(start)+j(end))*1e-9 + mean*dt + tt*(j(end)-j(start))
    deck = """.model pn d is=20f n=1.15 isr=1n nr=2 tt=30n vj=.68 m=.4
Vd n ref pwl(0 -.25 1n -.25 3n .36 4n .36)
Vref ref 0 2.5
D1 n ref pn
.tran to=4n maxstep=2p rtol=1e-6 maxsteps=10000
.measure q i(D1) integral
.measure supply i(Vd) integral
"""
    for method in ("sdirk2","bdf","trap"):
        result = run("-", "tran.method="+method, text=deck)["results"]
        near(result["q"]["value"],expected,3e-6)
        near(result["supply"]["value"],-expected,3e-6)


def temperature_laws(run):
    # Evaluate the two absolute band gaps, independently of the
    # cancellation-free factored form used in the model.
    card = """.model pn d level=3 tlev=2 tref=30 js=2u n=1.3 gap1=.000473 gap2=1110
+ cj=.001 mj=.4 tm1=.001 tm2=2u tlevc=1 pb=.7
D1 n 0 pn area=6p
"""
    for temp in (-40, 30, 125):
        deck = card+f".temp {temp}\nVd n 0 .25 ac 1\n"
        dc = deck+".op\n.measure i i(D1)\n"
        ac = deck+".ac freq=7Meg\n.measure y i(D1) imag\n"
        t0, t = 303.15, temp+273.15
        def gap(x):
            return 1.16-.000473*x*x/(x+1110)
        shift = (gap(t0)/t0-gap(t)/t)/KQ + 3*math.log(t/t0)
        current = 2e-6*AREA*math.exp(shift/1.3)*math.expm1(.25/(1.3*KQ*t))
        near(run("-",text=dc)["results"]["i"]["value"],current)
        dt = temp-30
        grade = .4*(1+dt*(.001+2e-6*dt))
        imag = math.tau*7e6*AREA*.001*(1-.25/.7)**-grade
        near(run("-",text=ac)["results"]["y"]["value"],imag)
        if dt:
            for src, name, key, target in (
                    (dc,"gap1","i",current*(t/(1110+t)-t0/(1110+t0))/(KQ*1.3)),
                    (ac,"tm1","y",-imag*.4*dt*math.log1p(-.25/.7))):
                field = "D1."+name
                row = run("sensitivity","--json","-","--wrt",field,text=src)
                near(row["results"][key]["derivatives"][field],target)
    run("-",text=dc.replace("tm1=.001","tm1=1"),error="E_RANGE")
    run("-",text=dc.replace("gap2=1110","gap2=-1"),error="E_RANGE")


def check(run):
    bias(run)
    storage(run)
    temperature_laws(run)
    recombination(run)
    cold_emission(run)
    transit_ramp(run)
    noise(run)
    imports(run)
    # At 15 K the sidewall saturation can underflow while the bottom
    # law is finite. The forward exponential could restore ~197 nA.
    for field in ("jsw=1m ns=1", "isr=1m nr=1", "jtun=1m ntun=1", "jtunsw=1m ntun=1"):
        src = ".model pn d level=3 is=1p n=2 "+field+"\n"+DC.format(shape=SHAPE+" temp=-258.15")
        run("-",text=src.replace(".5\n","1.07\n"),error="E_RANGE")
    for field, shape, error in [("tlev=3",SHAPE,"E_RANGE"), ("cta=.1",SHAPE,"E_MODEL"),
                                ("bv=0",SHAPE,"E_RANGE"), ("pb=1 vj=1",SHAPE,"E_DUPLICATE"),
                                ("","w=2u","E_MODEL"), ("","area=5p w=3u l=4u","E_MODEL"),
                                ("","lm=2u","E_MODEL"), ("","m=0","E_RANGE"),
                                ("","area=-1","E_RANGE"), ("","temp=45 dtemp=1","E_MODEL"),
                                ("xw=-3u","w=1u l=2u","E_RANGE"), ("","pj=1 perim=2","E_DUPLICATE")]:
        run("-",text=MODEL+" "+field+"\n"+DC.format(shape=shape),error=error)
