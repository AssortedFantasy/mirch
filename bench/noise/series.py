"""Sample a series resonator on both sides of its pole and check the band integral."""
import argparse
import concurrent.futures
import functools
import itertools
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
import time


def expected(r, l, c, temp, lo, hi):
    # The power gain to the capacitor is 1/((1-x²)²+(x/Q)²).
    # Split into two real quadratics centered at ±b.
    f0 = 1 / (math.tau * math.sqrt(l*c))
    a = r*math.sqrt(c/l)/2
    b = math.sqrt(1 - a*a)

    def primitive(f, sign):
        x = f/f0
        log = math.log(((x+b)**2+a*a)/((x-b)**2+a*a))/(8*b)
        angle = (math.atan((x-b)/a)+math.atan((x+b)/a))/(4*a)
        return f0*(sign*log+angle)

    white = 4*1.380649e-23*(temp+273.15)*r
    # Loop current adds the factor (2 pi f C)². Multiplying the
    # integrand by x² flips the sign on the logarithmic term.
    voltage = math.sqrt(white*(primitive(hi, 1)-primitive(lo, 1)))
    current = math.sqrt(white*c/l*(primitive(hi, -1)-primitive(lo, -1)))
    return voltage, math.sqrt(white*(hi-lo)), current


def test(args, params):
    case, (f, q, temp, source, reverse, points) = params
    r = 50/q
    l, c = 50/(math.tau*f), 1/(50*math.tau*f)
    lo, hi = f*.0123, f*123
    actual, referred, current = expected(r, l, c, temp, lo, hi)
    body = [f"* Series Q={q} f0={f}", f".temp {temp}"]
    if source == "Vin":
        body += ["Vin in 0 0 ac 1", f"Rsource in a {r}"]
    else:
        body += ["Iin 0 a 0 ac 1", f"Rsource 0 a {r}"]
        referred /= r
    if reverse:
        body += [f"L1 0 b {l}", "Vmeter b pin 0", f"C1 pin a {c}"]
        probe = "v(a,pin)"
    else:
        body += [f"L1 a b {l}", f"C1 b 0 {c}"]
        probe = "v(b)"
    deck = "\n".join(body)+"\n"
    sense = ["L1", "C1"]
    if source == "Vin":
        sense += ["Rsource", "Vin"]
    if reverse:
        sense.append("Vmeter")
    measures = f".ac freq={f}\n.measure y {probe} mag\n"
    if args.currents:
        measures += "".join(f".measure i{part} i({part}) mag\n" for part in sense)
    trial = dict(case=case, f0=f, q=q, temp=temp, source=source, reverse=reverse,
                 points=points, wanted=actual, referred=referred)
    for name, exe in (("baseline", args.baseline), ("mirch", args.mirch)):
        if not exe:
            continue
        start = time.monotonic()
        p = subprocess.run([exe, "noise", "--input", source, "--band", str(lo),
                            str(hi), str(points), "-"], text=True, timeout=20, capture_output=True,
                           input=deck+measures)
        row = json.loads(p.stdout)
        trace = row.get("results", {}).get("y", {})
        trial[name] = dict(status=row["status"], error=row.get("error"),
                           out=trace.get("output_rms"), inp=trace.get("input_rms"),
                           method=trace.get("output_integration"), wall=time.monotonic()-start)
        if args.currents and row.get("status") == "ok":
            currents = [row["results"]["i"+part] for part in sense]
            trial[name]["max_current_error"] = max(
                max(abs(t["output_rms"]/current-1), abs(t["input_rms"]/referred-1))
                for t in currents)
    if args.ngspice:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"sense.cir"
            path.write_text(deck+f""".control
set numdgt=17
set wr_singlescale
noise {probe} {source} dec {(points-1)//4} {lo} {hi}
print onoise_total inoise_total
setplot noise1
wrdata spectrum.dat onoise_spectrum inoise_spectrum
quit
.endc
.end
""")
            p = subprocess.run([args.ngspice, "-n", "-b", path], cwd=tmp, text=True,
                               capture_output=True, timeout=30, check=True)
            out, inp = map(float, re.findall(r"[oi]noise_total\s*=\s*(\S+)", p.stdout))
            rows = (Path(tmp)/"spectrum.dat").read_text().splitlines()
            if len(rows) != points:
                raise ValueError((trial, p.stdout, p.stderr))
            # Compare spectra at the actual sampled frequencies, separately
            # from assessing how both tools integrate between them.
            differences = []
            for raw in rows:
                hz, onoise, inoise = map(float, raw.split())
                x = hz/f
                expect = math.sqrt(4*1.380649e-23*(temp+273.15)*r) / math.hypot(1-x*x, x/q)
                differences.extend((abs(onoise/expect-1),
                                    abs(inoise/(referred/math.sqrt(hi-lo))-1)))
            trial["ngspice"] = dict(out=out, inp=inp, max_spectral_error=max(differences))
    return trial


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--ngspice", type=lambda f: Path(f).resolve())
    parser.add_argument("--currents", action="store_true", help="Also test loop current probes")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    cases = itertools.product((1e3, 1e6, 2.4e9), (1, 10, 100, 1000),
                              (-40, 27, 125), ("Vin", "Iin"), (False, True), (9, 41, 401))
    failures = []
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as workers:
        for row in workers.map(functools.partial(test, args), enumerate(cases)):
            print(json.dumps(row), flush=True)
            d = row["mirch"]
            if (d["status"] != "ok" or d["method"] != "passive_contour"
                    or d.get("max_current_error", 0)>1e-8
                    or not math.isclose(d["out"], row["wanted"], rel_tol=1e-8)
                    or not math.isclose(d["inp"], row["referred"], rel_tol=1e-9)):
                failures.append(row["case"])
    if failures:
        raise SystemExit(f"{len(failures)} mismatches, first case {failures[0]}")
