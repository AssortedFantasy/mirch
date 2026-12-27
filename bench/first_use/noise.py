"""Compare the native noise interface with the first-use AC oracle and a coupled bridge."""
import argparse
import json
import math
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

from workflows import noise, verify


FOUR_KT = 4*1.380649e-23*300.15


def measure(binary, deck, count=0, cancelled=False, source="Vin"):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "noise.cir")
        path.write_text(deck+"\n.end\n")
        band = ["--band", "1", "100k", str(count)] if count else []
        proc = subprocess.run([binary, "--noise", "--input", source, "--kelvin", "300.15",
                               "--contributors", *band, path],
                              text=True, capture_output=True, timeout=10)
    status = "incomplete" if cancelled else "ok"
    if proc.returncode != int(cancelled):
        raise ValueError(f"expected {status}, exit {proc.returncode}, "
                         f"got {proc.stdout[:450]} {proc.stderr[:200]}")
    report = json.loads(proc.stdout)
    if report["status"] != status:
        raise ValueError(f"expected {status}, got {proc.stdout[:450]}")
    input_psd_unit = "V^2/Hz" if source == "Vin" else "A^2/Hz"
    if report["spectrum"] != "one_sided" or report["input_psd_unit"] != input_psd_unit:
        raise ValueError("unexpected input spectrum or units")
    for output in report["results"].values():
        if output["output_psd_unit"] != "V^2/Hz" or len(output["points"]) != (count or 1):
            raise ValueError("unexpected output units or point count")
    return report


def close(label, observed, reference):
    verify(label, observed, reference, abs(reference)*1e-9)


def check_dividers(binary, ac):
    oracle = noise(ac)
    deviations = {}
    for kind, cap in [("plain", ""), ("filtered", "Cshunt mid 0 1u")]:
        for count in (51, 501):
            report = measure(binary, f"""Vin supply 0 ac 1
Ra supply mid 10k
Rb mid 0 10k
{cap}
Eread out 0 mid 0 5
.ac freq=1
.measure before v(mid) mag
.measure after v(out) mag""", count)
            for name in ("before", "after"):
                key = f"{kind}_{name}"
                result = report["results"][name]
                spectra = oracle["rows_Hz_out_in_V_per_sqrt_Hz"][key]
                stride = (count-1)//50
                for p, (f, out, inp) in zip(result["points"][::stride], spectra, strict=True):
                    close("frequency Hz", p["hz"], f)
                    close("output PSD", p["output_psd"], out*out)
                    close("input PSD", p["input_psd"], inp*inp)
                target = oracle["answers"][key]
                close("input RMS", result["input_rms"], target["in_rms_V"])
                deviations[f"{key}_{count}"] = result["output_rms"]/target["out_rms_V"]-1
                tolerance = 0.01 if count == 51 else 1e-4
                verify(f"{key}, {count} points, RMS relative error",
                       deviations[f"{key}_{count}"], 0, tolerance)
    return deviations


def check_bridge(binary, base, drive="Vin rail 0 ac 1"):
    # Two voltage dividers with a differential shunt. Their Thevenin
    # resistances add for differential noise, even at perfect signal null.
    balanced = base == 10000
    report = measure(binary, f"""{drive}
Ra rail left 10k
Rb left 0 10k
Rc rail right 10k
Rd right 0 {base}
Ccouple left right 100n
.ac freq=1234
.measure diff v(left,right) mag""", count=51, cancelled=balanced, source=drive.split()[0])
    result = report["results"]["diff"]
    left, right = 5000, 1/(1/10000+1/base)
    if set(report["sources"]) != {"Ra", "Rb", "Rc", "Rd"}:
        raise ValueError("bridge source attribution changed")
    for i, p in enumerate(result["points"]):
        f = 10**(i/10)
        close("bridge Hz", p["hz"], f)
        factor = 1/(1+1j*math.tau*f*1e-7*(left+right))
        target = FOUR_KT*(left+right)*abs(factor)**2
        close(f"{base} ohm output PSD at {f} Hz", p["output_psd"], target)
        powers = dict(zip(report["sources"], p["source_output_psd"], strict=True))
        for name, z in [("Ra", left), ("Rb", left), ("Rc", right), ("Rd", right)]:
            resistance = base if name == "Rd" else 10000
            close(f"{name} contribution", powers[name], FOUR_KT*abs(z*factor)**2/resistance)
        if balanced:
            if p["input_psd"] is not None or p.get("input_status") in (None, "ok"):
                raise ValueError(f"{drive} balanced bridge has zero gain at {f} Hz, got {p}")
        else:
            expected = (0.5-base/(10000+base))*factor
            close("bridge gain", complex(p["gain_real"], p["gain_imag"]), expected)
            close("bridge input PSD", p["input_psd"], target/abs(expected)**2)
    if balanced and result["input_rms"] is not None:
        raise ValueError("input RMS is undefined for a balanced bridge")
    pole = math.tau*1e-7*(left+right)
    integral = (math.atan(pole*1e5)-math.atan(pole))/pole
    target = math.sqrt(FOUR_KT*(left+right)*integral)
    tolerance = 1e-7 if result.get("output_integration") == "passive_contour" else 0.01
    verify("bridge output RMS", result["output_rms"], target, tolerance*target)


def check_attenuator(binary):
    report = measure(binary, """Vin signal 0 ac 1
Eatten rail 0 signal 0 1e-20
Ra rail mid 10k
Rb mid 0 10k
.ac freq=1234
.measure tiny v(mid) mag""")
    p, = report["results"]["tiny"]["points"]
    close("tiny gain", complex(p["gain_real"], p["gain_imag"]), 5e-21)
    close("tiny gain input PSD", p["input_psd"], FOUR_KT*5000/(5e-21)**2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, nargs="?", default=Path("out/mirch"))
    parser.add_argument("--ac", type=Path, help="optional separate binary for the AC oracle")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    binary = args.binary.resolve()
    try:
        deviations = check_dividers(binary, args.ac.resolve() if args.ac else binary)
        check_attenuator(binary)
        check_bridge(binary, 20000)
        check_bridge(binary, 10000)
        check_bridge(binary, 10000, "Vin feed 0 ac 1\nEbuf rail 0 feed 0 1")
        check_bridge(binary, 10000, "Vin feed 0 ac 1\nLfeed feed rail 500u")
        check_bridge(binary, 10000, "Iin 0 rail ac 1")
    except Exception as error:
        parser.error(f"{error}\nReplay with python3 {shlex.join(sys.argv)}")
    if args.show:
        print(json.dumps({"rms_relative_error": deviations}, indent=2))
