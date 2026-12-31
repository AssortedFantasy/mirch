"""Opt-in electrical and diagnostic checks for the 42 Exa reports."""
import argparse
import concurrent.futures
import json
import math
import re
from pathlib import Path
import subprocess
import tempfile
import time

CASES = Path(__file__).resolve().parent / "cases"
CMG = {12, 23, 24, 30, 36}
# Regression landmarks in volts, not claims of hardware accuracy.
VOLTAGES = {
    3: ("vo", .777921), 4: ("v_end", 9.56919), 5: ("vo", 14.2321),
    6: ("vo", 47.0397), 7: ("val", .284163), 12: ("vd8", 0),
    13: ("v_end_a", .973124), 14: ("val", 1.8), 15: ("vo", -1.5),
    16: ("v1", 3.25264), 17: ("ve", -.090526), 18: ("v_dc", 15.58245),
    19: ("vneu", 32.24352), 20: ("vc", 1.127381), 22: ("vo", 1.701074),
    23: ("vq", .301849), 24: ("vq", .6), 26: ("vo", .44486434),
    28: ("vo", 3.00695), 31: ("vp", 12.84597), 33: ("vo", 7.49227),
    34: ("vo", 45.19014), 35: ("vo", 6.84845), 41: ("vmax", 1.65063946),
}
REFUSALS = {
    1: ("E_NEWTON", "nearly singular BSIM4 private charge matrix"),
    2: ("E_NEWTON", "possible gate charge discontinuity"),
    11: ("E_TIME_RESOLUTION", "Eamp has differential input"),
    21: ("E_STEP", "Check the BSIM4 bias range"),
    25: ("E_TIME_RESOLUTION", "possible gate charge discontinuity"),
    32: ("E_HB_ORDER", "gate current"),
}
PERIOD = {8: 900.84e-12, 9: 100e-9, 10: 100e-9, 29: 1.65482e-9,
          30: 281.297e-12, 36: 307.458e-12, 38: 69.2966e-6}
OPTIONS = {
    8: "--warmup 10n --rise outp 1.8 --probe outp",
    9: "--period 100n", 10: "--period 100n", 13: "--extract", 14: "--fold",
    29: "--warmup 5n --rise outp 3.3 --probe outp",
    30: "--warmup 3n --rise outp 0.7 --probe outp",
    34: "tran.method=sdirk2", 35: "tran.method=trap",
    36: "--warmup 1n --rise n1 0.35 --probe n1 --phase-noise @all 10Meg 5 --frozen-compact-noise",
    38: "--warmup 80u --rise c1 2.5 --probe c1",
    40: "--compact-geometry", 41: "tran.method=trap",
}


def require(ok, detail):
    if not ok:
        raise ValueError(str(detail)[:500])


def near(value, target, absolute=0, relative=0):
    require(math.isclose(value, target, abs_tol=absolute, rel_tol=relative),
            f"got {value}, expected {target}")


def check(args, i, work):
    path, = CASES.glob(f"{i:02d}_*")
    cmd = [args.mirch]

    def invoke(*words, code=0, raw=False):
        result = subprocess.run([*cmd, *words, *([] if raw else ["--json"])], cwd=work,
                                text=True, capture_output=True, timeout=args.timeout)
        require(result.returncode == code, result.stdout or result.stderr)
        return result.stdout if raw else json.loads(result.stdout)

    if i in (27, 37, 42):
        flags = []
        if i != 42:
            ports = ("--port p1,0,50 --port p2,0,50 --band 1 1G 30" if i == 27 else
                     "--port in,0,50 --port out,0,50 --band 1k 1G 41")
            data = invoke("ports", path, *ports.split(), "--touchstone", raw=True)
            path = work / f"{i}.s2p"
            path.write_text(data)
            flags = ["--dc", "extrapolate"]
        fit = invoke("channel", path, "--ohms", "50", "50", "--max-error",
                     {27: "0.02", 37: "0.05", 42: "0.01"}[i], *flags)
        require(fit["gain_bound"] <= 1 + fit["passivity_tol"], fit)
        require(max(fit["fit_error"], fit["validation_error"]) < 1e-8, fit)
        if i == 42:
            tau, = fit["time_constants_s"]
            near(tau, 5e-12 * (100/3), relative=1e-6)
        return "fit"

    options = OPTIONS.get(i, "").split()
    if i in CMG:
        copied = work / path.name
        copied.write_bytes(path.read_bytes())
        path = copied
        options.extend(["--osdi", args.asap7 / "process.osdi"])
    if i == 8:
        invalid = invoke("pss", path, "--period", "2n", code=1)
        require(invalid["error"]["code"] == "E_PSS" and "Vkick" in invalid["error"]["message"], invalid)
    mode = "pss" if i in PERIOD else "sensitivity" if i in (18, 40) else "run"
    row = invoke(mode, path, *options, code=1 if i in REFUSALS or i == 39 else 0)
    if i in REFUSALS:
        code, hint = REFUSALS[i]
        # The last retry may hit either the step limit or two adjacent times.
        codes = (code, "E_TIME_RESOLUTION") if i == 21 else (code,)
        require(row["solve"] == "failed" and row["error"]["code"] in codes
                and hint in row["error"]["message"], row)
        if i in (1, 2, 25):
            text = path.read_text()
            control = work / f"control-{i}.cir"
            control.write_text(text.replace("80p 80p", "800p 800p") if i == 1 else
                               text.replace("capmod=0", "capmod=2"))
            near(invoke("run", control)["results"]["vo"]["value"],
                 {1: .078491, 2: 1.799041, 25: 1.160252}[i], 1e-4)
        if i == 11:
            # A separate, bounded amplifier stays off. The 1 M / 2 k
            # divider then determines the output voltage.
            control = work / "limited.cir"
            control.write_text(path.read_text().replace("Eamp vbg0 0 c2 c1 200",
                               "Bamp vbg0 0 V={limit(200*(v(c2)-v(c1)),0,5)}"))
            near(invoke("run", control)["results"]["vbg_v"]["value"], 5*2/1002, 1e-7)
        if i == 21:
            bias = re.search(r"Ms9 has intrinsic Vds=(\S+) V", row["error"]["message"])
            require(bias, row)
            near(float(bias[1]), 888.05349, absolute=.1)
            bounded = invoke("run", CASES.parent / "bounded_filter.cir",
                             "tran.rtol=1e-4", "tran.atol=1e-7")
            for key, value in (("v20", .872344), ("v100", .772505), ("vo", .726119)):
                near(bounded["results"][key]["value"], value, 1e-5)
            # The two phase clocks are one double apart at 60 ns and
            # 120 ns. On the simpler access network a quiet terminal used
            # to veto Jacobian integration at the first of those edges.
            warm = work / "warm.cir"
            source = (CASES.parent / "bounded_filter.cir").read_text()
            warm.write_text(source.replace("0.395 u0=0.0461", "0.398 u0=0.0443")
                            .replace("-0.395 u0=0.0182", "-0.440 u0=0.0165")
                            .replace("rgatemod=3 rbodymod=1", "rgatemod=0 rbodymod=0")
                            .replace(".temp -40", ".temp 27"))
            for method in ("sdirk2", "bdf"):
                check_warm = invoke("run", warm, "tran.method=" + method)
                for key, value in (("v20", .87386430), ("v100", .77870817), ("vo", .73093533)):
                    near(check_warm["results"][key]["value"], value, 3e-6)
        if i == 32:
            # A zero-volt series ammeter cannot change the physics.
            control = work / "gate.cir"
            text = path.read_text()
            for variant in (text.replace("Rg in g 50", "Rg in g2 50\nVsense g2 g 0"),
                            text.replace("Rg in g 50", "Rg in g2 50\nLs g2 g 1n"),
                            text.replace("igcmod=1", "igcmod=1 rgatemod=1")):
                control.write_text(variant)
                refusal = invoke("run", control, code=1)
                require(refusal["error"]["code"] == code, refusal)
            transient = text.split(".hb freq")[0].replace("tone(", "sin(").replace("1G 0)", "1G 0 0 90)")
            control.write_text(transient + ".tran 0.5p 8n\n.four 1G 100 v(d) v(g)\n.end\n")
            reference = invoke("run", control)["results"]
            drain = reference["four.v(d)"]["harmonics"][0]["magnitude"]
            gate = reference["four.v(g)"]["harmonics"][0]["magnitude"]
            near(drain, .230921, 1e-6)
            near(gate, .120122, 1e-6)
            for order, tolerance in ((31, 5e-7), (63, 1e-7)):
                deck = text.replace("harmonics=5", f"harmonics={order}")
                control.write_text(deck.replace(".end", ".measure vg1 v(g) mag k=1\n.end"))
                solved = invoke("run", control)["results"]
                near(solved["vd1"]["value"], drain, tolerance)
                near(solved["vg1"]["value"], gate, tolerance)

            # Two 50 mV tones. The third-order product at 990 MHz has
            # a larger drain response than the 1 GHz fundamental.
            pair = text.split(".hb freq")[0].replace("Vin in 0 tone(0.65 0.15 1G 0)",
                "V1 mid 0 tone(0.65 0.05 1G 0)\nV2 in mid tone(0 0.05 1.01G 0)")
            time_deck = pair.replace("tone(", "sin(").replace("G 0)", "G 0 0 90)")
            control.write_text(time_deck + ".tran 2p 110n\n.four 10Meg 101 v(d) v(g)\n.end\n")
            reference = invoke("run", control)["results"]
            for order, tolerance in ((5, 65e-6), (9, 2e-6)):
                control.write_text(pair + f""".hb freq=1G harmonics={order} freq2=1.01G harmonics2={order} rtol=1e-6
.measure fund v(d) mag k=1 l=0
.measure im3 v(d) mag k=2 l=-1
.measure gate v(g) mag k=1 l=0
.end
""")
                solved = invoke("run", control)["results"]
                for name, node, harmonic in (("fund", "d", 100), ("im3", "d", 99), ("gate", "g", 100)):
                    peak = reference[f"four.v({node})"]["harmonics"][harmonic-1]["magnitude"]
                    near(solved[name]["value"], peak, tolerance)
        return "unresolved " + row["error"]["code"]
    require(row["solve"] == "ok", row)
    if i in PERIOD:
        near(row["period_s"], PERIOD[i], relative=.002)
        require(max(row["scaled_residual"], row["scaled_correction"]) <= 1, row)
        if i in (9, 10):
            states = row["states"]
            output = states["out2"]["mean"]
            near(states["i(L1)"]["mean"], output/20, 5e-7)
            near(states["sw"]["mean"], 1.005*output, 1e-5)
        if i == 36:
            noise = row["phase_noise"]
            require(noise["compact_assumption"] == "frozen_bias", noise)
            near(noise["ssb_dbc_per_hz"], -103.236, .1)
        if i == 38:
            transient = invoke("run", path)
            require(transient["stats"]["steps"] < 30000, transient["stats"])
            near(transient["results"]["vmax"]["value"], 5, .001)
        return "periodic"
    results = row["results"]
    if i == 39:
        require(row["status"] == "incomplete" and results["rin"]["status"] == "zero_conductance", row)
        near(results["gain"]["value"], -1.6691125, 1e-5)
        near(results["rout"]["value"], 914.873, .01)
        return "open input"
    if i == 40:
        near(results["td"]["value"], 316.438e-12, 1e-13)
        near(results["td"]["derivatives"]["Mp.l"], 1.84849e-5, relative=.005)
        return "geometry"
    name, target = VOLTAGES[i]
    require(results[name]["unit"] == "V" and results[name]["status"] == "ok", results)
    near(results[name]["value"], target, 2e-5, 2e-4)
    if i in (13, 14, 31):
        require(row["stats"]["method"] == "bdf", row["stats"])
    if i == 3:
        # Both gates are off at 560 ns. Once the inductor current
        # reaches zero there is no path through either bare channel.
        # The departing voltage across the winding must vanish too.
        control = work / "commutation.cir"
        control.write_text(path.read_text().replace(".end", """.measure off i(L1) at=560n
.measure drop v(sw,out) at=560n
.end"""))
        for load in (19.9, 20, 20.1):
            meter = invoke("run", control, f"Rload.r={load}")["results"]
            near(meter["off"]["value"], 0, 1e-12)
            near(meter["drop"]["value"], 0, 1e-8)
    if i == 28:
        # Resolve the small signed remainder after eight switching periods.
        control = work / "flux.cir"
        control.write_text(path.read_text().replace(".end", """.measure start i(Llk) at=0
.measure final i(Llk) at=80u
.measure phi v(p1,p1m) integral
.measure reverse v(p1m,p1) avg
.end"""))
        for method in ("auto", "trap"):
            meter = invoke("run", control, f"tran.method={method}")["results"]
            area = 10e-6*(meter["final"]["value"] - meter["start"]["value"])
            near(area, 29.50e-12, relative=.002)
            near(meter["phi"]["value"], area, relative=1e-8)
            near(meter["reverse"]["value"], -area/80e-6, relative=1e-8)
    if i == 34:
        pss = invoke("pss", path, "--warmup", "100u", "--period", "10u", "--probe", "b4")
        near(pss["states"]["b4"]["mean"], 70.63269, .005)
    if i == 18:
        def sample(r):
            return invoke("run", path, "tran.method=bdf", "tran.rtol=1e-7",
                          f"Rload.r={r}")["results"][name]["value"]
        near(results[name]["derivatives"]["Rload.r"], (sample(20.1)-sample(19.9))/.2,
             relative=.002)
        # Edit just one junction. This checks the specialized device
        # partials independently of the linear resistor derivative above.
        def diode(r):
            deck = work / "diode.cir"
            text = path.read_text().replace("D1 a vp dpow", "D1 a vp single")
            card = f".model single d is=1e-9 n=1.5 rs={r} cjo=100p"
            deck.write_text(text.replace("Va va", card + "\nVa va"))
            return invoke("run", deck, "tran.method=bdf", "tran.rtol=1e-7")["results"][name]["value"]
        near(results[name]["derivatives"]["D1.rs"], (diode(.055)-diode(.045))/.01,
             relative=.002)
    return "solved"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--asap7", type=Path, help="local all-corners process directory with CMG 107")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--timeout", type=float, default=60)
    parser.add_argument("--case", type=int, choices=range(1, 43), action="append")
    args = parser.parse_args()
    args.mirch = args.mirch.resolve()
    cases = args.case or range(1, 43)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        if args.asap7:
            args.asap7 = args.asap7.resolve()
            library = (args.asap7 / "process.lib").read_text()
            for key in ("tt", "ff"):
                section = library.split(f".lib {key.upper()}\n")[1].split(".endl")[0]
                (work / f"asap7_{key}.inc").write_text(section)
        elif set(cases) & CMG:
            if args.case:
                parser.error("Requested CMG case requires --asap7")
            print("Skipping 12, 23, 24, 30 and 36 without --asap7")
            cases = sorted(set(cases) - CMG)
        cases = sorted(set(cases))

        def run(i):
            start = time.monotonic()
            try:
                result = check(args, i, work)
            except (ValueError, KeyError, subprocess.TimeoutExpired) as exc:
                print(f"{i:02d} FAIL {exc}", flush=True)
                return False
            print(f"{i:02d} {result} ({time.monotonic()-start:.3f} s)", flush=True)
            return True

        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            passed = list(pool.map(run, cases))
        return int(not all(passed))


if __name__ == "__main__":
    raise SystemExit(main())
