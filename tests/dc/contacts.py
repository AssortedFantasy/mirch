"""Optional BSIM4 and CMG 111 contact checks. See tests/dc/README.md."""

import argparse
import json
import math
from pathlib import Path
import subprocess


def run(command, deck, *, max_newton=None):
    proc = subprocess.run([*command, "--generic", "-"], input=deck, capture_output=True,
                          text=True, timeout=10)
    data = json.loads(proc.stdout)
    if proc.returncode or data["status"] != "ok":
        raise AssertionError(f"{deck}\n{data}")
    if max_newton is not None and data["stats"]["newton"] > max_newton:
        raise AssertionError(f"Expensive bias for {deck}\n{data['stats']}")
    return {key: result["value"] for key, result in data["results"].items()}


def check(command, device):
    # Clamp the drain to calibrate the nonlinear current. Then remove
    # the clamp and inject that current plus the exact 1 TOhm leakage.
    # The independent 1 A loop changes only the second node's voltage.
    load = "Vgate g 0 0.1\n" + device
    ref = run(command, load + """Vref a 0 0.35
.op
.measure supply i(Vref)
""")
    drain = -ref["supply"]
    assert drain > 0
    for sign in (-1, 1):
        data = run(command, f"""Idiff b a {sign}
Rshunt a b 10u
Ra a 0 1t
Iload 0 a {drain + 0.35e-12}
{load}.op
.measure plus v(a)
.measure minus v(b)
.measure drop v(a,b)
.measure drain i(M1)
""")
        expected = {"plus": .35, "minus": .35 - sign*1e-5, "drop": sign*1e-5, "drain": drain}
        for key, want in expected.items():
            if not math.isclose(data[key], want, rel_tol=1e-10):
                raise AssertionError(f"{device} {key} expected {want}, got {data}")

    # A gate with DC leakage disabled draws only displacement
    # current. Long after each ramp the rail supplies the 10 POhm
    # load and the prescribed current. Reverse the ammeter and
    # request the contact drop from both sides of that sensor.
    gate = device.replace("M1 a g 0 0", "M1 0 load 0 0")
    for method in ("sdirk2", "bdf", "trap"):
        for start, end, sign in (("mid", "load", 1), ("load", "mid", -1)):
            data = run(command, f"""V1 in 0 .7
Rpdn in mid 10u
Vmeter {start} {end} 0
Rload load 0 1e16
Idrive load 0 pwl(0 0 2p 0 4p 20p 8p 20p 10p 0)
{gate}.tran to=15p maxstep=1p method={method}
.measure drop v(in,mid) at=6p
.measure reverse v(load,in) at=6p
.measure sense i(Vmeter) at=6p
.measure supply i(V1) at=6p
.measure feed i(Rpdn) at=6p
.measure tail i(Rpdn) at=15p
""")
            drive = 20e-12 + 7e-17
            expected = {"drop": 1e-5*drive, "reverse": -1e-5*drive, "sense": sign*drive,
                        "supply": -drive, "feed": drive, "tail": 7e-17}
            for key, want in expected.items():
                if not math.isclose(data[key], want, rel_tol=2e-5):
                    raise AssertionError(f"{method} {gate} {key} expected {want}, got {data}")


def board(command, fixture, source, wire, drop, resistance, extra):
    # Real bias points with a conducting PMOS at nearly zero Vds.
    # Preserve the independent test of tiny known loads in check().
    root = Path(__file__).resolve().parents[2] / "bench/unfamiliar"
    deck, sep, _ = (root / fixture).read_text().partition(".tran")
    assert sep
    data = run(command, deck + f""".op
.measure source i({source})
.measure feed i({wire})
.measure drop v({drop})
.measure check {extra}
""")
    feed = data["feed"]
    if not (feed > 0 and math.isclose(-data["source"], feed, rel_tol=1e-8)
            and math.isclose(data["drop"], resistance * feed, rel_tol=1e-8)):
        raise AssertionError(f"{fixture}: supply current or drop disagrees: {data}")
    return data


def translated(command, cards, geometry):
    # Two switches on isolated rails, coupled by a capacitor. A change
    # in the common reference cannot alter the DC selection or send
    # current into either reference. Reverse one reference orientation.
    def deck(volts):
        lines = [cards, f"Vp p 0 {volts}", f"Vm 0 m {volts}", "C1 yp ym 2f"]
        for k in ("p", "m"):
            lines.extend([f"Vh{k} h{k} {k} .7", f"Va{k} a{k} {k} .07", f"Vb{k} b{k} {k} .63",
                          f"Mp0{k} y{k} {k} a{k} h{k} mp {geometry}",
                          f"Mn0{k} y{k} h{k} a{k} {k} mn {geometry}",
                          f"Mp1{k} y{k} h{k} b{k} h{k} mp {geometry}",
                          f"Mn1{k} y{k} {k} b{k} {k} mn {geometry}",
                          f".measure y{k} v(y{k},{k})", f".measure r{k} i(V{k})"])
        return "\n".join([*lines, ".op", ""])

    origin = run(command, deck(0))
    shifted = run(command, deck(48), max_newton=32)
    for k in ("p", "m"):
        value = shifted["y"+k]
        assert abs(value - .07) < .001, shifted
        assert abs(value - origin["y"+k]) < 1e-9, shifted
        assert abs(shifted["r"+k]) < 1e-15, shifted


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary")
    parser.add_argument("--osdi", help="also check the trusted BSIM-CMG 111 module")
    args = parser.parse_args()
    check([args.binary], """M1 a g 0 0 mn w=1u l=180n
.model mn nmos (level=54 vth0=0.45 u0=0.05)
""")
    translated([args.binary], """.model mn nmos level=54 vth0=.3 u0=.05
.model mp pmos level=54 vth0=-.3 u0=.02""", "w=1u l=180n")
    package = board([args.binary], "04_package_pdn_prbs/repro_series_rail.cir",
                    "Vvrm", "Rpkg_vdd", "vdd_src,vdd_die", 0.1, "i(Rpkg_vss)")
    assert math.isclose(package["check"], package["feed"], rel_tol=1e-8), package
    if args.osdi:
        translated([args.binary, "--osdi", args.osdi], """.model mn nmos level=111 rdsmod=2
.model mp pmos level=111 rdsmod=2""", "nfin=2 l=30n")
        fabric = board([args.binary, "--osdi", args.osdi],
                       "05_mixed_rc_fabric/fabric_coupled.cir", "Vfin", "Rfg0",
                       "vdd_f0,vdd_f", 0.5, "v(l2_m3)")
        assert abs(fabric["check"]) < 1e-6, fabric
        check([args.binary, "--osdi", args.osdi], """M1 a g 0 0 mn l=30n nfin=2
.model mn nmos (level=111 rdsmod=2)
""")


if __name__ == "__main__":
    main()
