"""Opt-in raw SKY130 wrappers and standard cell against a local ngspice 47."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile


def invoke(cmd, folder):
    result = subprocess.run(cmd, cwd=folder, capture_output=True, text=True, timeout=60)
    if result.returncode:
        raise RuntimeError(f"{cmd} failed\n{result.stderr[-500:]}\n{result.stdout[-500:]}")
    return result.stdout


def check(folder, args):
    nfet, pfet = "nfet_01v8", "pfet_01v8_hvt"
    paths = [args.pr / "cells" / part / f"sky130_fd_pr__{part}__{kind}.corner.spice"
             for kind in ["tt", "mismatch"] for part in [nfet,pfet]]
    paths.append(args.hd / "cells/inv/sky130_fd_sc_hd__inv_1.spice")
    source = "".join(f'.include "{path.resolve(strict=True)}"\n' for path in paths)
    (folder / "sky.lib").write_text(source)

    def mirch(deck):
        path = folder / "run.mi"
        path.write_text('components sky from "sky.lib" units(w=1um,l=1um) scale 1um\n' + deck)
        row = json.loads(invoke([args.mirch.resolve(),path],folder))
        return [result["value"] for result in row["results"].values()]

    def ngspice(deck, analysis, signals, filename):
        # Use SPARSE for the reference noise solve. The KLU run issued
        # conductance warnings and did not produce a spectrum here.
        solver = "" if filename == "spectrum" else "klu"
        path = folder / "ng.cir"
        path.write_text(f"""SKY130 checked wrapper control
{deck}
.option scale=1u
.include "sky.lib"
.temp 25
.option {solver} reltol=1e-7 abstol=1e-15 vntol=1e-10 trtol=1
.control
set numdgt=17
set wr_singlescale
{analysis}
wrdata {filename} {signals}
.endc
.end
""")
        invoke([args.ngspice.resolve(),"-b",path],folder)
        return [list(map(float,line.split())) for line in (folder/filename).read_text().splitlines()]

    for nm in (650,1300):
        gate,ref,copy = mirch(f"""net gate, drain, tracked, out
ref = I(0,gate,10uA)
meter = V(gate,drain,0V)
follower = E(p=tracked,n=0,cp=gate,cn=0,value=1)
copy = V(out,tracked,0V)
a = sky.sky130_fd_pr__nfet_01v8(d=drain,g=gate,s=0,b=0,w=650nm,l=150nm)
b = sky.sky130_fd_pr__nfet_01v8(d=out,g=gate,s=0,b=0,w={nm}nm,l=150nm)
bias = op(temperature=298.15K)
vg = bias.v(gate)
i_ref = bias.i(meter.p)
i_copy = bias.i(copy.p)
""")
        _,vg,iref,icopy = ngspice(f"""Iref 0 g 10u
Vref g d 0
E1 c 0 g 0 1
Vcopy b c 0
Xref d g 0 0 sky130_fd_pr__nfet_01v8 w=.65 l=.15
Xcopy b g 0 0 sky130_fd_pr__nfet_01v8 w={nm/1000} l=.15""",
                                    "op","v(g) i(vref) i(vcopy)",f"op{nm}")[0]
        print(f"copy {nm} nm, gate V {gate:.12g} vs {vg:.12g}, copy A {copy:.12g} vs {icopy:.12g}")
        assert abs(ref-10e-6) < 1e-14 and abs(ref-iref) < 1e-13 and abs(gate-vg) < 1e-7
        assert abs(copy-icopy) < 1e-11 and (nm != 650 or abs(ref+copy) < 1e-13)

    gain, = mirch("""net x,y,pwr,yy
supply = V(pwr,0,1.8V)
drive = V(x,0,0.9V,ac=1V)
dut = sky.sky130_fd_sc_hd__inv_1(A=x,VGND=0,VNB=0,VPB=pwr,VPWR=pwr,Y=y)
meter = V(y,yy,0V)
load = C(yy,0,9.520620000000001fF)
small = ac(freq=1MHz,temperature=298.15K)
gain = mag(small.v(y))
""")
    analog = """Vdd pwr 0 1.8
Vin x 0 0.9 ac 1
X0 x 0 0 pwr pwr y sky130_fd_sc_hd__inv_1
Vload y yy 0
Cload yy 0 9.520620000000001f"""
    _, reference = ngspice(analog,"ac lin 1 1meg 1meg","mag(v(y))","gain")[0]
    noise = json.loads(invoke([args.mirch.resolve(),"noise","run.mi","--input","drive",
                               "--observe","gain"],folder))
    density = math.sqrt(noise["results"]["gain"]["points"][0]["output_psd"])
    hz, spectrum = ngspice(analog,"noise v(y) Vin dec 10 1meg 2meg\nsetplot noise1",
                           "onoise_spectrum","spectrum")[0]
    print(f"1 MHz gain {gain:.12g} vs {reference:.12g}, V/√Hz {density:.12g} vs {spectrum:.12g}")
    assert hz == 1e6 and math.isclose(gain,reference,rel_tol=1e-6)
    assert math.isclose(density,spectrum,rel_tol=1e-6)

    for edge,low,high in [("rising",0,1.8),("falling",1.8,0)]:
        polarity = "falling" if low == 0 else "rising"
        start,end,charge = mirch(f"""net x,y,pwr,yy
supply = V(pwr,0,1.8V)
drive = V(x,0,pwl(0s,{low}V,1ns,{low}V,1088.5548333333334ps,{high}V,10ns,{high}V))
dut = sky.sky130_fd_sc_hd__inv_1(A=x,VGND=0,VNB=0,VPB=pwr,VPWR=pwr,Y=y)
meter = V(y,yy,0V)
load = C(yy,0,9.520620000000001fF)
step = tran(start=dc,stop=2ns,rtol=1e-4,atol=1uV,maxstep=1ps,temperature=298.15K)
launch = crossings(step.v(x), {edge}=.9V).first
arrival = crossings(step.v(y), {polarity}=.9V).first
charge = integral(step.i(supply.p))
""")
        rows = ngspice(f"""Vdd pwr 0 1.8
Vin x 0 pwl(0 {low} 1n {low} 1088.5548333333334p {high} 10n {high})
X0 x 0 0 pwr pwr y sky130_fd_sc_hd__inv_1
Vload y yy 0
Cload yy 0 9.520620000000001f""","tran 1p 2n 0 1p","v(x) i(vdd) v(y)",edge)

        def crossing(i):
            a,b = next((a,b) for a,b in zip(rows,rows[1:]) if (a[i]-.9)*(b[i]-.9) <= 0)
            return a[0] + (.9-a[i]) * (b[0]-a[0]) / (b[i]-a[i])

        delay = crossing(3)-crossing(1)
        rail = math.fsum((b[0]-a[0])*(a[2]+b[2])/2 for a,b in zip(rows,rows[1:]))
        print(f"{polarity} output, delay s {end-start:.12g} vs {delay:.12g}, Vdd C {charge:.12g} vs {rail:.12g}")
        assert abs(end-start-delay) < .1e-12 and abs(charge-rail) < .02e-15


parser = argparse.ArgumentParser(description=__doc__)
for name in ["mirch","ngspice","pr","hd"]:
    parser.add_argument(name,type=Path)
with tempfile.TemporaryDirectory() as directory:
    check(Path(directory),parser.parse_args())
