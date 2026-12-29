"""Run Pass 4 and the interaction audit with a BSIM4 build. See README.md."""
import argparse
import json
import math
from pathlib import Path
import subprocess

CASES = Path(__file__).resolve().parent / "cases"
# Original result, reference voltage, absolute budget and additional
# samples. An endpoint alone misses a lost transition or the wrong branch.
SAMPLES = {
    1: ("vr", 0, 5e-6, "r", [("2.5u", -.2*math.pi), ("7.5u", .2*math.pi)]),
    2: ("vo", 1, 1e-9, "out", [("1u", .5), ("2u", 1)]),
    3: ("m", .07036997, 1e-5, "y", [("2u", .42670880), ("5u", .87761320),
                                    ("41.1u", .96391939), ("45u", .09855272)]),
    4: ("vn1", .55622021, 1e-5, "n1", []),
    6: ("vout_end", 3.365578, .0002, "out", [("3u", .913557), ("5u", 3.389481),
                                             ("8u", 3.394343)]),
    7: ("m", 9.738053, .0003, "out", [("40n", .002246), ("1u", 1.941152),
                                      ("4u", 9.135090), ("8u", 8.812232), ("39u", 7.157466)]),
    8: ("m", .286613, .00005, "vbg", [("50n", .082383), ("100n", .291108), ("400n", .286622)]),
    9: ("vout_rail", 1.150189, 5e-6, "out", [("20n", 1.149950), ("140n", 1.150184)]),
    10: ("m", 2.416e-6, .0002, "out", [("1.6n", -.100673), ("2n", 1.8),
                                       ("7n", 1.8), ("10n", .000204)]),
    11: ("vout_end", 1.8, .0002, "out", [("2n", 0), ("6n", 1.718655),
                                         ("12n", 1.803483), ("14n", -.000004)]),
}


def near(name, actual, expected, limit):
    if not abs(actual - expected) <= limit:
        raise ValueError(f"{name} got {actual}, expected {expected} ± {limit}")


def check(path, args):
    def run(*options, command="run", body=None, refusal=False):
        proc = subprocess.run([args.mirch, "--threads", "1", command, "--json",
                               path if body is None else "-", *options],
                              input=body, text=True, capture_output=True, timeout=args.timeout)
        if proc.returncode != int(refusal):
            raise ValueError(f"exit {proc.returncode} {proc.stderr[-300:]} {proc.stdout[:300]}")
        row = json.loads(proc.stdout)
        if row["solve"] != ("failed" if refusal else "ok"):
            raise ValueError(row.get("error", row["solve"]))
        return row

    def measure(results, name, expected, limit, unit="V"):
        entry = results[name]
        if entry["status"] != "ok" or entry["unit"] != unit:
            raise ValueError(entry)
        near(name, entry["value"], expected, limit)

    index = int(path.name[:2])
    if index == 5:
        # Integrating an inactive arm still accumulates -0.5 us. Closing
        # the switch would require an impulse of -0.5 nC into the capacitor.
        row = run(refusal=True)
        error = row["error"]
        if (error["code"] != "E_SWITCH" or row.get("results")
                or not all(t in error["message"] for t in ("-500 mV", "impulse", "idt"))):
            raise ValueError(error)
        gated = path.read_text().replace("if(v(in)>1, 1e6*idt(v(in)-1), 0)",
                                         "1e6*idt(if(v(in)>1,v(in)-1,0))")
        results = run("--ask", "charge i(B1) integral", body=gated)["results"]
        measure(results, "vo", .125, 3e-6)
        measure(results, "charge", -.5e-9, 1e-15, "C")
        return "E_SWITCH on original, gated control verified"
    if index in (12, 13):
        flags = ["--band", "10", "100k", "21", "--wrt", "Cp.c"] if index == 12 else ["--common-mode"]
        row = run("--diff-probe", "Vp,Vn", *flags, command="stb")
        if not row["points"]:
            raise ValueError("missing frequency response")
        for z in row["points"]:
            expected = 2/(1 + 2j*math.pi*z["hz"]*.001) if index == 12 else 0
            near(z["hz"], complex(z["real"], z["imag"]), expected, 1e-10)
        if index == 12:
            near("phase margin", row["phase_margin_deg"], 120, 1e-7)
            near("scaled gradient", 1e-6*row["phase_margin_gradient"]["Cp.c"], 0, 1e-8)
        elif row["phase_status"] != "unresolved":
            raise ValueError("zero common-mode gain has no phase")
        return "loop response verified"
    if index == 14:
        results = run("--wrt", "Rload.r", command="sensitivity")["results"]
        measure(results, "vo", 1.23072036, 2e-5)
        near("dV/dR", results["vo"]["derivatives"]["Rload.r"], .00089839867, 2e-8)
        cycle = run("--period", "10u", "--warmup", "40u", "--probe", "out", command="pss")
        for endpoint in ("start", "end"):
            near(endpoint, cycle["states"]["out"][endpoint], 1.23072036, 2e-5)
        return "rectifier, dV/dR and periodic state verified"

    name, voltage, limit, node, probes = SAMPLES[index]
    flags = []
    for time, _ in probes:
        flags.extend(["--ask", f"at_{time.replace('.', '_')} v({node}) at={time}"])
    row = run(*flags)
    results = row["results"]
    measure(results, name, voltage, limit)
    for time, expected in probes:
        measure(results, "at_" + time.replace(".", "_"), expected, limit)
    if index == 9:
        measure(results, "vm2_end", 0, 1e-6)
        # Across the fast input edge, the first CMOS pair presents
        # 14 fF to the drive. Account for motion at both opposite plates.
        fast = path.read_text().replace("500p", "10p")
        for method in ("bdf", "trap"):
            edge = run("tran.method="+method, "tran.maxsteps=30000",
                       "--ask", "area i(Vin) integral from=10n to=10.01n",
                       "--ask", "m0 v(m1) at=10n", "--ask", "m1end v(m1) at=10.01n",
                       "--ask", "o0 v(out) at=10n", "--ask", "o1 v(out) at=10.01n",
                       body=fast)["results"]
            dm = edge["m1end"]["value"] - edge["m0"]["value"]
            dv = edge["o1"]["value"] - edge["o0"]["value"]
            measure(edge, "area", 4e-15*dm + 5e-15*dv - 14e-15*1.8, 1e-20, "C")
            measure(edge, name, voltage, limit)
    if index == 10:
        measure(results, "m", voltage, 2e-7)
    if index == 11:
        measure(results, "vrx_max", 1.82563, .002)
    return f"{results[name]['value']:.9g} V, {row['stats']['steps']} steps"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--timeout", type=float, default=45)
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    errors = []
    for index in range(1, 15):
        path, = CASES.glob(f"{index:02}_*.cir")
        try:
            result = check(path, args)
            if args.show:
                print(path.stem, result, flush=True)
        except (ValueError, KeyError, subprocess.TimeoutExpired) as error:
            errors.append(f"{path.name} {error}")
    if errors:
        raise SystemExit("\n".join(errors))


if __name__ == "__main__":
    main()
