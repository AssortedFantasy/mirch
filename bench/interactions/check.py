"""Exercise pairs of shunt loads on a feedback node. See README.md for the predictions."""
import argparse
import cmath
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from itertools import combinations, product
import json
import math
from pathlib import Path
import random
import shlex
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"python"))
from mirch._worker import WorkerError, decode

ANALYSES = ("op", "dc", "ac", "stb", "sensitivity", "tran", "tangent", "pss")
COMPACT = {
    "BSIM4": """Mn out out 0 0 mn w=4u l=.18u
.model mn nmos (level=54 version=4.8.3 vth0=.4 u0=.05 rgatemod=3 rbodymod=1 rdsmod=1 rsh=10 rshg=5)""",
    "CMG": """Mc out out 0 0 mc l=30n nfin=4
.model mc nmos (level=111 rdsmod=2)""",
}


@dataclass
class Branch:
    cards: str
    low: float   # equilibrium current at low drive
    high: float  # equilibrium current at high drive
    g: float     # incremental DC conductance at high drive
    y: complex   # incremental AC admittance at high drive


def conditions(seed):
    gen = random.Random(seed)
    return dict(lo=gen.uniform(.25, .32), hi=gen.uniform(.52, .55),
                r=gen.uniform(800, 1250), c=gen.uniform(70e-12, 110e-12),
                gm=gen.uniform(.5e-3, 1.5e-3), hz=gen.uniform(.6e6, 1.2e6),
                rise=gen.uniform(40e-9, 180e-9), k=gen.uniform(.55, .98))


def laws(p):
    lo, hi = p["lo"], p["hi"]
    s = 1j*math.tau*p["hz"]
    vt = 300.15*1.380649e-23/1.602176634e-19
    # Diode-connected BJT has Vbc=0. Include the base current in the
    # emitter conductance, but only transport current in forward storage.
    def diode(v):
        return 50e-15*math.expm1(v/vt)
    g = 50e-15*math.exp(hi/vt)/vt
    # Use the BJT model's historical Boltzmann and charge constants.
    vtb = 300.15*1.38064852e-23/1.6021766208e-19
    gb = 50e-15*math.exp(hi/vtb)/vtb
    beta = 1e-3
    # Primary and secondary inductances, with a resistive secondary load.
    mutual2 = p["k"]**2 * 100e-6*50e-6
    zk = 1000 + s*100e-6 - s*s*mutual2/(500 + s*50e-6)
    delay = cmath.tanh(s*10e-9)
    zt = 300*(1000 + 300*delay)/(300 + 1000*delay)
    return {
        "idt": Branch("""Bi mem 0 V={idt(1e7*v(out,mem),@initial)}
Ri out mem 4k""", 0, 0, 0, s/(1e7+s)/4000),
        "ddt": Branch("Bd out 0 I={25p*ddt(v(out))}", 0, 0, 0, s*25e-12),
        "limit": Branch("Bl out 0 I={limit(.5m*v(out),0,220u)}", .5e-3*lo, 220e-6, 0, 0),
        "Q": Branch("Cq out 0 Q={50p*(x+x^3)}", 0, 0, 0, s*50e-12*(1+3*hi*hi)),
        "Flux": Branch("""Rf out a 1k
Lf a 0 Flux={50u*(x+1e6*x^3)}""", lo/1000, hi/1000, .001,
                       1/(1000+s*50e-6*(1+3*hi*hi))),
        "K": Branch(f"""Rk out k 1k
Lk k 0 100u
Ls sec 0 50u
K1 Lk Ls {p["k"]}
Rs sec 0 500""", lo/1000, hi/1000, .001, 1/zk),
        "T": Branch("""Td out 0 rx 0 z0=300 td=10n
Rt rx 0 1k""", lo/1000, hi/1000, .001, 1/zt),
        "SW": Branch("""Sc out 0 out 0 swm
.model swm sw (ron=10k roff=1meg vt=.42 vh=.07)""", lo/1e6, hi/1e4, 1e-4, 1e-4),
        "VSWITCH": Branch("""Sv out 0 out 0 vsm
.model vsm vswitch (ron=10k roff=1meg von=.48 voff=.36)""", lo/1e6, hi/1e4, 1e-4, 1e-4),
        "BJT": Branch("""Q1 out out 0 pq
.model pq npn (is=50f bf=100 cje=12p mje=0 tf=4n)""",
                      1.01*50e-15*math.expm1(lo/vtb), 1.01*50e-15*math.expm1(hi/vtb),
                      1.01*gb, 1.01*gb+s*(12e-12+4e-9*gb)),
        "D": Branch("""D1 out 0 dm
.model dm d (is=50f cjo=9p vj=2 m=.5 tt=2n)""", diode(lo), diode(hi), g,
                    g+s*(9e-12/math.sqrt(1-hi/2)+2e-9*g)),
        "MOS1": Branch("""Mf out out 0 0 nf w=1u l=1u
.model nf nmos (level=1 vto=.3 kp=1m cgs=30p)""",
                       .5*beta*max(0, lo-.3)**2, .5*beta*(hi-.3)**2,
                       beta*(hi-.3), beta*(hi-.3)+s*30e-12),
    }


class Failure(Exception):
    def __init__(self, status, detail):
        self.status = status
        super().__init__(detail)


def run(args, command, deck):
    proc = subprocess.run([args.mirch, "--threads", "1", *command], input=deck.encode(),
                          capture_output=True, timeout=args.timeout)
    if proc.returncode < 0 or not proc.stdout:
        raise Failure("error", f"exit {proc.returncode} {proc.stderr[:200].decode(errors='replace')}")
    row = decode(proc.stdout)
    if proc.returncode or row.get("status") != "ok" or row.get("solve") != "ok":
        error = row.get("error", {})
        code = error.get("code", row.get("status"))
        message = error.get("message", "")
        # Only classify known capability boundaries. A failed iteration
        # in a normally supported analysis must remain an error.
        status = "error"
        if code == "E_STEPS":
            status = "budget"
        elif (code == "E_ANALYSIS" and ("for a discrete switch" in message or
                                        "uses ddt on a delayed network" in message) or
              code == "E_PSS" and message.endswith(("requires event, delay or moving-storage derivatives.",
                                                      "needs an autonomous smooth law for periodic tangents.")) or
              code == "E_SENSITIVITY" and message.startswith("Unsupported device ")):
            status = "unsupported"
        raise Failure(status, f"{code} {message}")
    return row


def number(entry, unit):
    if entry["status"] != "ok" or entry["unit"] != unit or not math.isfinite(entry["value"]):
        raise Failure("error", f"bad answer {entry}")
    return entry["value"]


def module(args, pair):
    return ["--osdi", args.osdi] if "CMG" in pair else []


def calibrate(args, name, p):
    """Clamp just the compact port. The joined circuit has no voltage clamp."""
    def ask(v, analysis):
        deck = f'Vtest out 0 {v} ac 1\n{COMPACT[name]}\n{analysis}\n.end\n'
        return run(args, [*module(args, [name]), "run", "--json", "-"], deck)["results"]

    def current(v):
        return -number(ask(v, ".op\n.measure bias i(Vtest)")["bias"], "A")
    hi, dv = p["hi"], 1e-5
    g = (current(hi+dv)-current(hi-dv))/(2*dv)
    ac = ask(hi, f'.ac freq={p["hz"]}\n.measure re i(Vtest) real\n.measure im i(Vtest) imag')
    y = -complex(number(ac["re"], "A"), number(ac["im"], "A"))
    return Branch(COMPACT[name], current(p["lo"]), current(hi), g, y)


def volt_seconds(pair, p, conductance):
    # Integrate KCL across the rising edge. For a branch with linear
    # DC conductance g, residual area is ∫(i - g*v)dt, in coulombs.
    lo, hi, r, gm = (p[k] for k in ("lo", "hi", "r", "gm"))
    dv = hi-lo
    residual = {
        "idt": dv/(4000*1e7),  # v(out,mem)/Ri = dVmem/dt/(Ri*rate)
        "ddt": 25e-12*dv,
        "Q": 50e-12*(dv + hi**3-lo**3),
        "Flux": -50e-6*(dv + hi**3-lo**3)/1000**2,
        "K": -100e-6*dv/1000**2,  # secondary current is zero at both ends
        "T": 10e-9*(1/300 - 300/1000**2)*dv,  # Y'(0)*dv
    }
    if any(name not in residual for name in pair):
        return None
    area = hi*4e-6 - dv*(.3e-6 + p["rise"]/2)
    stored = p["c"]*dv + sum(residual[name] for name in pair)
    return area - stored/(1/r + gm + conductance)


def request(pair, analysis, p, loads, steps):
    a, b = [loads[n] for n in pair]
    lo, hi, r, gm, c, hz = (p[k] for k in ("lo", "hi", "r", "gm", "c", "hz"))
    g = 1/r + gm
    start = lo*g + a.low + b.low
    end = hi*g + a.high + b.high
    ac = g + 1j*math.tau*hz*c + a.y + b.y
    derivative = hi / (r*r*(g+a.g+b.g))
    initial = hi
    source = str(end)
    command = ["run", "--json", "-"]
    output = ".measure vo v(out)"
    target = {"vo": (hi, 1e-7)}
    task = ".op"
    if analysis == "dc":
        # idt() is held at its initial value in a static sweep.
        if "idt" in pair:
            start += (lo-hi)/4000
        task = f".dc Iexc {start} {end} {end-start}"
        target = {"lo": (lo, 1e-7), "hi": (hi, 1e-7)}
    elif analysis in ("ac", "stb"):
        task = f".ac freq={hz}"
        source += " ac 1m"
        output = ".measure re v(out) real\n.measure im v(out) imag"
        phasor = .001/ac
        if analysis == "stb":
            command = ["stb", "--json", "-", "--probe", "Vcut"]
            phasor = gm/(ac-gm)
        target = {"real": (phasor.real, 1e-7), "imag": (phasor.imag, 1e-7)}
    elif analysis in ("tran", "tangent"):
        initial = lo
        source = f'pulse({start} {end} .3u {p["rise"]} {p["rise"]} 4u 10u)'
        task = f".tran to=9u maxstep=60n rtol=1e-5 atol=1e-9 maxsteps={steps}"
        output = ".measure vo v(out) at=4u"
        target = {"vo": (hi, 2e-6)}
        if analysis == "tran":
            output += "\n.measure low v(out) at=8.9u\n.measure edge v(out) rise=1 level=.42"
            target["low"] = (lo, 2e-6)
            area = volt_seconds(pair, p, a.g+b.g)
            if area is not None:
                output += "\n.measure area v(out) integral from=0 to=4u"
                target["area"] = (area, 2e-11)
    elif analysis == "pss":
        # Small-signal excursion, with peak amplitude set by the admittance.
        source = f"sin({end} {abs(ac)*.0002} {hz})"
        task = f".tran to={5/hz} maxstep={1/hz/80} rtol=1e-5 atol=1e-9 maxsteps={steps}"
        output = f".measure vo v(out) at={4/hz}"
        command = ["pss", "--json", "-", "--period", str(1/hz), "--warmup", str(4/hz), "--probe", "out"]
        target = {"mean": (hi, 3e-6), "ripple": (4e-4, 3e-6),
                  "phase_sample": (hi - .0002*ac.imag/abs(ac), 3e-6)}
    if analysis in ("sensitivity", "tangent"):
        command = ["sensitivity", "--json", "-", "--wrt", "Rload.r"]
        if "idt" in pair and analysis == "sensitivity":
            derivative = hi/(r*r*(g+a.g+b.g+1/4000))
        target["slope"] = (derivative, abs(derivative)*(2e-3 if analysis == "tangent" else 2e-5))

    deck = f"""Iexc 0 out {source}
Vcut out fb 0
Gfb out 0 fb 0 {gm}
Rload out 0 {r}
Cload out 0 {c}
{a.cards}
{b.cards}
{task}
{output}
.end
"""
    return command, deck.replace("@initial", str(initial)), target


def read(row, analysis, hz):
    if analysis == "pss":
        if not math.isclose(row["frequency_hz"], hz) or row["probe"] != "out":
            raise Failure("error", "wrong orbit")
        return {"mean": row["mean_v"], "ripple": row["ripple_pp_v"],
                "phase_sample": row["states"]["out"]["start"]}
    if analysis == "stb":
        point, = row["points"]
        if not math.isclose(point["hz"], hz):
            raise Failure("error", "wrong frequency")
        return {k: point[k] for k in ("real", "imag")}
    if analysis == "dc":
        low, high = row["sweep"]["points"]
        return {"lo": number(low["results"]["vo"], "V"), "hi": number(high["results"]["vo"], "V")}
    results = row["results"]
    if analysis == "ac":
        return {"real": number(results["re"], "V"), "imag": number(results["im"], "V")}
    answer = {"vo": number(results["vo"], "V")}
    if analysis == "tran":
        answer["low"] = number(results["low"], "V")
        if "area" in results:
            answer["area"] = number(results["area"], "V*s")
        if not 3e-7 < number(results["edge"], "s") < 4e-6:
            raise Failure("wrong", "edge outside rising interval")
    if analysis in ("tangent", "sensitivity"):
        answer["slope"] = results["vo"]["derivatives"]["Rload.r"]
    return answer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", default=str(ROOT/"out/mirch"))
    parser.add_argument("--osdi", help="trusted BSIM-CMG 111 module")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--analysis", choices=ANALYSES, nargs="+", default=ANALYSES)
    parser.add_argument("--pair", help="single pair, e.g. K+Q")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--timeout", type=float, default=10.)
    parser.add_argument("--steps", type=int, default=200000, help="transient accepted-step budget")
    parser.add_argument("--strict", action="store_true", help="also fail on unavailable analyses or models")
    parser.add_argument("--report", type=Path, help="write JSON with every generated deck and prediction")
    args = parser.parse_args()
    if min(args.jobs, args.steps) < 1 or not (0 < args.timeout < math.inf):
        parser.error("jobs, steps and timeout must be finite and positive")
    p = conditions(args.seed)
    loads = laws(p)
    pairs = list(combinations([*loads, *COMPACT], 2))
    if args.pair:
        keys = args.pair.split("+")
        pairs = [pair for pair in pairs if len(keys) == 2 and set(pair) == set(keys)]
        if not pairs:
            parser.error("unknown pair")
    build = decode(subprocess.check_output([args.mirch, "--version", "--json"], timeout=args.timeout))
    calibration = {}
    for name in COMPACT:
        if any(name in pair for pair in pairs):
            if name == "BSIM4" and not build["models"]["bsim4"]:
                continue
            if name == "CMG" and (not args.osdi or not build["models"]["osdi"]):
                continue
            try:
                loads[name] = calibrate(args, name, p)
            except (Failure, ValueError, TypeError, KeyError, WorkerError, OSError, subprocess.TimeoutExpired) as e:
                calibration[name] = str(e)

    def check(task):
        pair, analysis = task
        case = dict(pair="+".join(pair), analysis=analysis)
        for name in pair:
            if name in calibration:
                return dict(case, status="error", detail=f"{name} calibration {calibration[name]}")
            if name not in loads:
                return dict(case, status="skipped", detail=f"{name} unavailable")
        command, deck, target = request(pair, analysis, p, loads, args.steps)
        command = [*module(args, pair), *command]
        case.update(command=command, deck=deck, expected=target)
        start = time.monotonic()
        try:
            row = run(args, command, deck)
            case["steps"] = row.get("stats", {}).get("steps")
            case["actual"] = read(row, analysis, p["hz"])
            for name, (want, budget) in target.items():
                got = case["actual"][name]
                if not math.isfinite(got) or abs(got-want) > budget:
                    raise Failure("wrong", f"{name} got {got}, expected {want} ± {budget}")
            case["status"] = "pass"
        except Failure as e:
            case.update(status=e.status, detail=str(e))
        except subprocess.TimeoutExpired:
            case.update(status="timeout", detail=f"exceeded {args.timeout} s")
        except (ValueError, TypeError, KeyError, WorkerError, OSError) as e:
            case.update(status="error", detail=str(e))
        case["seconds"] = time.monotonic()-start
        return case

    with ThreadPoolExecutor(args.jobs) as pool:
        cases = list(pool.map(check, product(pairs, args.analysis)))
    statuses = ["pass", "unsupported", "skipped", "budget", "timeout", "error", "wrong"]
    print(f"seed {args.seed}   {len(pairs)} load pairs   {len(cases)} cases")
    print("analysis   " + "".join(f"{s:>12}" for s in statuses))
    for analysis in args.analysis:
        counts = Counter(c["status"] for c in cases if c["analysis"] == analysis)
        print(f"{analysis:11}" + "".join(f"{counts[s]:12}" for s in statuses))
    failures = [c for c in cases if c["status"] != "pass" and
                (args.strict or c["status"] not in ("unsupported", "skipped"))]
    if failures:
        case = max(failures, key=lambda c: statuses.index(c["status"]))
        print(case["status"], case["detail"])
        command = [sys.executable, __file__, "--mirch", args.mirch, "--seed", str(args.seed),
                   "--steps", str(args.steps), "--timeout", str(args.timeout),
                   "--pair", case["pair"], "--analysis", case["analysis"]]
        if args.osdi:
            command.extend(["--osdi", args.osdi])
        if args.strict:
            command.append("--strict")
        print(shlex.join(command))
    if len(cases) == 1:
        print(json.dumps(cases[0], indent=2, allow_nan=False))
    if args.report:
        args.report.write_text(json.dumps(dict(build=build, seed=args.seed, parameters=p, cases=cases),
                                          allow_nan=False)+"\n")
    return int(bool(failures))


if __name__ == "__main__":
    sys.exit(main())
