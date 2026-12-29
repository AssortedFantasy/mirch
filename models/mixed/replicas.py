"""Voltage equivalence and deliberate symmetry breaks in compact arrays."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def deck(family, copies=2):
    vdd = "1" if family == "cmg" else "1.2"
    rows = [f"Vdd rail 0 {vdd}", f"Vin a 0 pulse(0 {vdd} 50p 25p 25p 500p 1n)"]
    if family == "cmg":
        n, p = "l=30n nfin=3", "l=30n nfin=5"
        options = "level=111 rdsmod=1 rgatemod=1 rgext=5"
        rows += [f".model nf nmos ({options})", f".model pf pmos ({options})"]
    else:
        n, p = "w=1u l=180n ad=0", "w=2u l=180n"
        options = "level=54 version=4.8.3 rbodymod=1"
        rows += [f".model nf nmos ({options} vth0=0.35 u0=0.05)",
                 f".model pf pmos ({options} vth0=-0.35 u0=0.025)"]
    for i in range(copies):
        gate = "a"
        for j in range(4):
            name = f"{i}_{j}"
            rows += [f"Mn{name} y{name} {gate} 0 0 nf {n}",
                     f"Mp{name} y{name} {gate} rail rail pf {p}", f"C{name} y{name} 0 2f"]
            gate = f"y{name}"
    rows += [".tran to=500p maxstep=2p rtol=1e-5 atol=1e-8",
             ".measure first v(y0_1) rise=1 level=0.5",
             f".measure delay v(y{copies-1}_1) rise=1 level=0.5",
             f".measure out v(y{copies-1}_3) at=175p",
             f".measure mismatch v(y{copies-1}_1,y0_1) at=70p"]
    return "\n".join(rows) + "\n"


def check(engine, model, root):
    cmd = [engine, "--osdi", model]

    def verify(row, reduced):
        stats = row["stats"]
        if row["status"] != "ok" or (stats["unknowns"] < stats["original_unknowns"]) != reduced:
            raise ValueError(f"Expected reduced={reduced}, received {row}")
        return {name: data["value"] for name, data in row["results"].items()}

    def solve(text, *opts, reduced=False):
        run = subprocess.run([*cmd, *opts, "-"], input=text, capture_output=True, text=True,
                             cwd=root, timeout=20)
        if run.returncode:
            raise ValueError(run.stdout[:400] + run.stderr[:400])
        return verify(json.loads(run.stdout), reduced)

    for family in ("cmg", "bsim4"):
        two = deck(family)
        one = deck(family, 1)
        got = solve(two, reduced=True)
        full = solve(two, "--generic")
        if got != solve(one) or got["mismatch"] or got["delay"] != got["first"]:
            raise ValueError(f"{family} voltages differ on identical chains: {got}")
        for name, atol in dict(first=1e-14, delay=1e-14, out=2e-5, mismatch=1e-6).items():
            if abs(got[name] - full[name]) > atol:
                raise ValueError(f"{family} {name} differs from full solve: {got} {full}")
        rail = ".measure charge i(Vdd) integral\n"
        single = solve(one + rail)["charge"]
        both = solve(two + rail)["charge"]
        if single >= 0 or not math.isclose(2*single, both, rel_tol=1e-4):
            raise ValueError(f"{family} lost supply current: {single} vs {both}")
        solve(two + ".measure drain i(Mn1_0) at=80p\n")
        solve(two + ".measure energy p(Vdd) integral\n")
        solve(two + ".nodeset v(y1_1)=0.05\n")
        solve(two + "Cweak y0_1 y1_2 1e-18\n")
        solve(two + "Rweak y0_1 y1_2 100meg\n")
        solve(two.replace("Vdd rail", "Rfeed power rail 1\nVdd power"))
        other = two.splitlines()[1].replace("Vin a", "Vother b")
        solve(two.replace("y1_0 a ", "y1_0 b ") + other + "\n")
        solve(two.replace("C1_3 y1_3 0 2f", "C1_3 y1_3 0 2.000001f"))
        solve(two, "--trace", f"{family}.csv")
        solve(two, "--profile")
        if family == "bsim4":
            solve(two.replace("ad=0", "ad=100f", 1))
            solve(two.replace("ad=0", "ad=0 delvto=10m", 1))

        # Dropping a matched component must remap all surviving rows, including
        # the private gate and contact voltages on a later, slower chain.
        three = deck(family, 3).replace("C2_1 y2_1 0 2f", "C2_1 y2_1 0 6f")
        distinct = solve(three, reduced=True)
        reference = solve(three, "--generic")
        if distinct["delay"] <= distinct["first"] or abs(distinct["delay"] - reference["delay"]) > 1e-14:
            raise ValueError(f"{family} lost mismatched component: {distinct} {reference}")

        # An edit changes one copy only. Restoring the original deck must
        # restore the same electrical result and make it eligible again.
        field = "nfin=5" if family == "cmg" else "w=2u"
        (root / "chain.cir").write_text(two)
        batch = f"first chain.cir\nedit - Mn1_0.{field}\nback -\n"
        run = subprocess.run([*cmd, "--batch", "--reuse"], cwd=root, input=batch, text=True,
                             capture_output=True, timeout=30)
        if run.returncode:
            raise ValueError(run.stderr[:400] + run.stdout[:400])
        first, edit, back = [verify(json.loads(row), reduced) for row, reduced in
                             zip(run.stdout.splitlines(), [True, False, True], strict=True)]
        if first != back or first != got or first["delay"] == edit["delay"]:
            raise ValueError(f"{family} geometry edit or recovery failed: {first} {edit} {back}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(tmp))
