#!/usr/bin/env python3
"""Opt-in OpenVAF OSDI 0.5 checks. Uses explicitly supplied local compiler and modules."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
parser.add_argument("--openvaf", type=Path, required=True)
parser.add_argument("--cmg", type=Path, default=Path("out/models/ng/bsimcmg.osdi"))
args = parser.parse_args()


def close(actual, expected, rtol=1e-9):
    if not math.isclose(actual, expected, rel_tol=rtol):
        raise AssertionError(f"{actual:.17g} vs expected {expected:.17g}")


def check(module):
    def run(deck, *options, reject=None):
        cmd = [args.mirch, "--osdi", module, *options]
        if "-" not in options:
            cmd.append("-")
        p = subprocess.run(cmd, input=deck, text=True, capture_output=True, timeout=30)
        if reject is not None:
            if not p.returncode or reject not in p.stderr:
                raise AssertionError((cmd, deck, reject, p.stdout, p.stderr))
            return
        if p.returncode:
            raise AssertionError((cmd, deck, p.stdout, p.stderr))
        return json.loads(p.stdout)

    def slopes(deck):
        out = run(deck, "sensitivity", "--json", "--wrt", "N1.area")
        return {k: r["derivatives"]["N1.area"] for k, r in out["results"].items()}

    # The same descriptors inside a checked SPICE component. Terminal
    # count is per device and instance fields are independent of pin names.
    with tempfile.TemporaryDirectory() as temp:
        lib = Path(temp)/"parts.lib"
        source = Path(temp)/"top.mi"
        body = """.model amp osdi module=follower gain=3
.subckt stage inp out offset size=2
.model film osdi module=shunt g=1m
R1 inp 1 1k
N1 1 0 film area={size}
N2 out 0 1 0 offset amp
.ends stage
"""
        lib.write_text(body)
        source.write_text("""components fab from "parts.lib" spice
net drive, trim, y
a = V(drive,0,1V)
b = V(trim,0,0.25V)
dut = fab.stage(inp=drive,out=y,offset=trim,size=1)
load = R(y,0,1kOhm)
dc = op()
result = dc.v(y)
""")
        def checked(*options, error=None):
            cmd = [args.mirch,"--osdi",module,*options,source,"--json"]
            p = subprocess.run(cmd,capture_output=True,text=True,timeout=20)
            row = json.loads(p.stdout)
            if error:
                assert p.returncode and row["error"]["code"]==error,(p.stderr,row)
                return
            assert not p.returncode,(cmd,p.stderr)
            return row["results"]["result"]

        close(checked()["value"],1.75)
        close(checked("sensitivity","--wrt","dut.size")["derivatives"]["dut.size"],-.75)
        lib.write_text(body.replace("1 0 offset amp","1 0 amp"))
        checked(error="E_OSDI")
        lib.write_text(body.replace("area={size}", "g={size}"))
        checked(error="E_OSDI")

    flow = (HERE / "flow.cir").read_text()
    chain = (HERE / "chain.cir").read_text()
    # The second descriptor adds an MNA branch equation and reads a fifth pin.
    result = run(flow)["results"]
    close(result["v1"]["value"], .5)
    close(result["v2"]["value"], 1.75)
    close(slopes(flow)["v2"], -.75)
    terminal = run(flow, "bias", "--json")["devices"]["N2"]["terminals"]
    close(terminal["out"]["i"], -.00175)
    assert terminal["trim"]["node"] == "trim"
    assert "N2" in [d["name"] for d in run(flow, "inspect", "-", "trim", "--json")["devices"]]
    hot = """.model hot osdi module=selfheat
N1 p hot
V1 p 0 2
.op
.measure current i(V1)
"""
    close(run(hot)["results"]["current"]["value"], -2/96)
    readout = run(hot, "bias", "--json")
    die = readout["devices"]["N1"]["internal"]["@N1[die]"]
    close(die["kelvin"], 4/.96)
    close(die["joules"], 4e-6/.96)
    assert "@N1[die]" not in readout["nodes"]
    hb = flow.replace("V1 in 0 1", "V1 in 0 tone(1 0.5 10Meg 0)").replace(
        ".op", ".hb freq=10Meg harmonics=3").replace("v(x)", "v(x) real k=1").replace("v(out)", "v(out) real k=1")
    close(run(hb)["results"]["v2"]["value"], .75)
    # Combine private branches with 29 voltage rows inserted before them.
    joint = flow.replace(".op", chain.replace("V1 ", "Va ").replace("V2 ", "Vb ")
                         .replace("N1 ", "Na ").replace("N2 ", "Nb ")
                         .replace("i(V1)", "i(Va)").replace("i(V2)", "i(Vb)"))
    result = run(joint)["results"]
    for key, expected in (("ia", -1/16000), ("ib", -1/15000), ("ic", -.001), ("v2", 1.75)):
        close(result[key]["value"], expected)
    devices = run(chain, "inspect", "--json")["devices"]
    assert [len(d["internal_nodes"]) for d in devices if d["type"] == "osdi"] == [15, 14, 0]

    base = """.model load osdi module=shunt g=1m c=1n
R1 in x 1k
N1 x 0 load area=1
"""
    ac = base + """Vin in 0 ac 1
.ac freq=318309.8861837907
.measure re v(x) real
.measure im v(x) imag
"""
    # H = 1/(1 + area*(1+2j)). The same branch drives thermal noise.
    result = run(ac)["results"]
    close(result["re"]["value"], .25)
    close(result["im"]["value"], -.25)
    slope = slopes(ac)
    close(slope["re"], -.25)
    close(slope["im"], .125)
    noise = run(ac.split(".measure")[0]+".measure a v(x) mag\n", "noise", "--input", "Vin", "--contributors")
    point = noise["results"]["a"]["points"][0]
    for density in point["source_output_psd"]:
        # OpenVAF constants.vams uses a slightly older Boltzmann constant.
        close(density, 4*1.380649e-23*300.15*.001/(.002**2+.002**2), 2e-6)
    assert len(point["source_output_psd"]) == 2

    tran = base + """Vin in 0 pwl(0 0 1n 1)
.tran to=600n maxstep=5n rtol=1e-7 atol=1e-10
.measure sample v(x) at=500.5n
"""
    # A 1 ns ramp averages step responses symmetrically about one time constant.
    for method in ("", "method=bdf "):
        sample = run(tran.replace(".tran ", ".tran " + method))["results"]["sample"]["value"]
        close(sample, .5*(1-math.sinh(.001)/(.001*math.e)), 2e-7)
    close(slopes(tran)["sample"], -.25, 1e-6)
    mixed = flow.replace(".op", """.model fin nmos level=111
Mn in in 0 0 fin l=30n nfin=3
.op""")
    recorded = run(mixed, "--osdi", args.cmg, "--record")
    close(recorded["results"]["v2"]["value"], 1.75)
    assert [x["sha256"] for x in recorded["record"]["osdi"]] == [
        hashlib.sha256(path.read_bytes()).hexdigest() for path in (module, args.cmg)]
    # A separate weak load triggers wide DC refinement. N2 has a
    # branch-current column outside the wide node-voltage vector.
    small = mixed.replace(".op", """Vrail rail 0 0.7
Rcontact rail low 10u
Rleak low 0 1e16
.op
.measure feed i(Rcontact)
.measure drop v(rail,low)""")
    solved = run(small, "--osdi", args.cmg)
    assert solved["stats"]["method"] == "op-refined"
    close(solved["results"]["v2"]["value"], 1.75)
    close(solved["results"]["feed"]["value"], 7e-17)
    close(solved["results"]["drop"]["value"], 7e-22)
    run(flow, "--osdi", module, reject="Duplicate OSDI descriptor")
    run(flow.replace("module=shunt", "module=absent"), reject="No descriptor absent")
    run(flow.replace("N2 out 0 x 0 trim", "N2 out 0 x 0"), reject="expects 5 terminals")
    run(flow.replace("area=1", "g=1m"), reject="Wrong scope")
    run(flow.replace("area=1", "area=-1"), reject="out of bounds")
    run(chain.replace("bypass=0", "bypass=.5"), reject="Expected integer")


with tempfile.TemporaryDirectory() as work:
    library = Path(work) / "cell.osdi"
    subprocess.run([args.openvaf, HERE/"cell.va", "-o", library], check=True,
                   capture_output=True, text=True, timeout=60)
    check(library)
