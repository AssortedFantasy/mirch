"""Generate compact-model circuits that stress DC initialization."""

import argparse

BULK = """.model nmod nmos (level=54 vth0=0.45 u0=0.05)
.model pmod pmos (level=54 vth0=-0.45 u0=0.025)
"""

ADDER = """Vdd vdd 0 1.2
Vhi hi 0 1.2
Vlo lo 0 0
Vcin c0 0 pulse(0 1.2 200p 30p 30p 3n 6n)
.subckt nand2 a b out vdd
Mn1 out a mid 0 nmod w=2u l=180n
Mn2 mid b 0 0 nmod w=2u l=180n
Mp1 out a vdd vdd pmod w=2u l=180n
Mp2 out b vdd vdd pmod w=2u l=180n
Cnode out 0 2f
.ends nand2
.subckt fa a b cin sum cout vdd
Xn1 a b n1 vdd nand2
Xn2 a n1 n2 vdd nand2
Xn3 b n1 n3 vdd nand2
Xn4 n2 n3 xab vdd nand2
Xn5 xab cin n5 vdd nand2
Xn6 xab n5 n6 vdd nand2
Xn7 cin n5 n7 vdd nand2
Xn8 n6 n7 sum vdd nand2
Xn9 n5 n1 cout vdd nand2
.ends fa
"""


def adder():
    bits = "".join(f"Xfa{k} hi lo c{k} s{k} c{k+1} vdd fa\nCs{k} s{k} 0 5f\n"
                   for k in range(16))
    return ADDER + bits + "Ccout c16 0 10f\n" + BULK + """.tran to=3n maxstep=5p rtol=1e-2 atol=1e-4
.measure first v(c1) at=3n
"""


def chain(fin):
    if fin:
        supply, pulse = "0.8", "10p 10p 400p 1n"
        n, p, c = "nfinfet l=30n nfin=3", "pfinfet l=30n nfin=5", "2f"
        models = """.model nfinfet nmos (level=111 rdsmod=2)
.model pfinfet pmos (level=111 rdsmod=2)
"""
        stop, step, level = "1n", "2p", "0.4"
    else:
        supply, pulse = "1.2", "20p 20p 1n 3n"
        n, p, c = "nmod w=1u l=180n", "pmod w=2u l=180n", "5f"
        models = BULK
        stop, step, level = "3n", "5p", "0.6"
    sources = f"""Vdd vdd_src 0 {supply}
Rvdd vdd_src vdd 10
Cvdd vdd 0 100f
Vin n0 0 pulse(0 {supply} 100p {pulse})
"""
    stages = "".join(f"Mn{k} n{k+1} n{k} 0 0 {n}\nMp{k} n{k+1} n{k} vdd vdd {p}\n"
                     f"C{k} n{k+1} 0 {c}\n" for k in range(32))
    return sources + stages + models + f""".tran to={stop} maxstep={step} rtol=1e-5 atol=1e-8
.measure t_out v(n32) rise=1 level={level}
"""


def wired():
    base = """Vdd vdd 0 1.2
Vin n0 0 pulse(0 1.2 100p 30p 30p 400p 1n)
.model nch nmos (level=54 version=4.8.3 vth0=0.32 u0=0.05 rsh=10)
.model pch pmos (level=54 version=4.8.3 vth0=-0.32 u0=0.025 rsh=10)
"""
    stages = "".join(f"""Mp{k} m{k} n{k} vdd vdd pch w=2u l=180n nrs=1 nrd=1
Mn{k} m{k} n{k} 0 0 nch w=1u l=180n nrs=1 nrd=1
Rwire{k} m{k} n{k+1} 200
Cwire{k} n{k+1} 0 2f
Cmid{k} m{k} 0 1f
""" for k in range(500))
    return base + stages + """.tran to=280p maxstep=2p rtol=1e-3 atol=1e-5
.measure first v(n2) rise=1 level=0.6
.measure last v(n500) at=280p
"""


CASES = {"adder": (adder, "s15", "c16"), "fin": (lambda: chain(True), "n31", "n32"),
         "bulk": (lambda: chain(False), "n31", "n32"), "wired": (wired, "n499", "n500")}


def deck(name, transient=False):
    generate, high, low = CASES[name]
    text = generate()
    if not transient:
        text = text.partition(".tran")[0] + f""".op
.measure high v({high})
.measure low v({low})
.measure supply i(Vdd)
"""
    return text + ".end\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--transient", action="store_true")
    args = parser.parse_args()
    print(deck(args.case, args.transient), end="")
