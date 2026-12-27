"""Prepare the SKY130 NAND study offline and optionally check each timing decision."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "bench" / "pdk"))

from cases import Case, deck
from check import simulate
from sky130 import CORNERS, MANIFEST, PDK, PINS, require


def prepare(pdk, folder, corner):
    folder.mkdir(parents=True)
    shutil.copyfile(HERE / "nand.mi", folder / "nand.mi")
    # Keep the public card names. One bin per family includes the original
    # drawn width as its upper endpoint. Importing adjacent ranges here
    # would change which card the circuit uses at exactly 650 nm and 1 µm.
    cards = [pdk.cards[corner, t] for t in "np"]
    text = [f"* SKY130 HD {corner.upper()} for nand2_1. Only these two bins are installed."]
    for card in cards:
        text.append(card.render(card.name))
    (folder / "process.inc").write_text("\n".join(text) + "\n")
    return {c.name: {k: c.fields[k] for k in ("version", "wmin", "wmax", "lmin", "lmax")}
            for c in cards}


def run(executable, *args, text=None, expect_error=None):
    p = subprocess.run([executable, *args], text=True, input=text, capture_output=True, timeout=60)
    if p.returncode and not expect_error:
        raise ValueError(f"{args} {p.stderr[:500]}")
    report = json.loads(p.stdout)
    if expect_error:
        require(p.returncode and report.get("error", {}).get("code") == expect_error,
                f"expected {expect_error} on {args}, got {p.stdout[:500]}")
    return report


def verify_binding(mirch, path, cards):
    inspect = run(mirch, "--inspect", path, "--experiment", "late_A")
    require(inspect["temp"] == 27, f"expected 27 C, got {inspect['temp']}")
    models = {name.removeprefix("sky."): card for name, card in inspect["compact_models"].items()}
    require(cards.keys() == models.keys(), f"unexpected selected models {list(models)}")
    for name, card in cards.items():
        for key in ("wmin", "wmax", "lmin", "lmax"):
            require(float(card[key]) == models[name]["parameters"][key],
                    f"{name} {key} disagrees with process record")
    run(mirch, path, "--experiment", "late_A", "dut.upper.w=650.5nm", expect_error="E_BIN")


def selected(report):
    require(report["status"] == "ok", report.get("error", "missing result"))
    return {k: v["value"] for k, v in report["results"].items()}


def measure(pdk, path, c, mirch, ngspice):
    args = [path, "--experiment", "late_" + c.pin, f"ramp={c.ramp_ps}ps",
            "--ask", "t80 = crossings(step.v(out), falling=0.8*supply).first",
            "--ask", "t20 = crossings(step.v(out), falling=0.2*supply).first",
            "--ask", "slew = elapsed(t80, t20)"]
    base = selected(run(mirch, *args))
    fine = selected(run(mirch, *args, "tran.maxstep=1ps", "tran.rtol=1e-6", "tran.atol=1nV"))

    # cases.deck generates a separate, flat circuit from the verified cell
    # netlist. This also checks asymmetric source/drain order and body ties.
    text = deck(pdk, c, "mirch", step=5, rtol=1e-5, atol=1e-8)
    flat = selected(run(mirch, "-", text=text))
    for name, key in [("fall", "t50"), ("t80", "t80"), ("t20", "t20"),
                      ("charge", "charge"), ("qload", "qload")]:
        require(base[name] == flat[key],
                f"{c.label} checked {name} {base[name]} differs from flat {flat[key]}")

    rows = {"checked": base, "refined": fine}
    if ngspice:
        # Exercise the raw public subcircuits and corner files twice. The
        # PDK checker independently verifies model bounds and crossing counts.
        for key, tighten in [("raw", False), ("raw_refined", True)]:
            src = deck(pdk, c, "raw", fine=tighten)
            rows[key] = simulate(pdk, c, "raw", ngspice, src)["result"]
    for name, values in rows.items():
        # Signed load integral must agree with C*delta_V for this full fall.
        target = -c.vdd * c.load_ff * 1e-15
        require(abs(values["qload"] - target) < 1e-17,
                f"{c.label} {name} qload differs from {target} C")
        require(abs(values["slew"] - fine["slew"]) < 0.2e-12,
                f"{c.label} {name} 80%-20% fall differs from refined by at least 0.2 ps")
        require(abs(values["energy"] - fine["energy"]) < 1e-17,
                f"{c.label} {name} supply energy differs from refined by at least 10 aJ")
    return rows


def compare(pdk, folder, corner, ramp, args):
    result = {}
    for pin in "AB":
        case = Case("nand2", pin=pin, corner=corner, temp_c=27, ramp_ps=ramp, load_ff=10)
        result[pin] = measure(pdk, folder / "nand.mi", case, args.mirch, args.ngspice)
    gaps = {method: result["B"][method]["delay"] - result["A"][method]["delay"]
            for method in result["A"]}
    gap = gaps["refined"]
    spread = max(gaps.values()) - min(gaps.values())
    # Check the margin itself. A shared absolute tolerance on the two
    # delays can conceal a wrong ranking of nearly equal candidates.
    require(abs(gap) > 10 * spread, f"{corner} {ramp} ps pin decision unresolved: {gaps}")
    result["B_minus_A_s"] = gaps
    result["faster"] = "A" if gap > 0 else "B"
    times = [result[pin]["refined"]["delay"] * 1e12 for pin in "AB"]
    print(f"{corner:>4} {ramp:>8} {times[0]:10.4f} {times[1]:10.4f} "
          f"{gap*1e12:+10.4f} {spread*1e15:10.3f}   {result['faster']}", flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, help="verified inputs from bench/pdk/sky130.py")
    parser.add_argument("output", type=Path, help="new directory for editable studies")
    parser.add_argument("--mirch", type=Path, help="check the bindings with a BSIM4-enabled Mirch")
    parser.add_argument("--ngspice", type=Path, help="also check raw SKY130 wrappers in ngspice 47")
    args = parser.parse_args()
    if args.ngspice and not args.mirch:
        parser.error("--ngspice compares against --mirch")
    if args.ngspice:
        args.ngspice = args.ngspice.resolve()
    pdk = PDK(args.cache)
    args.output.mkdir(parents=True)
    report = dict(sources=PINS, manifest=sha256(MANIFEST.read_bytes()).hexdigest(),
                  temperature_C=27, vdd_V=1.8, load_F=10e-15, corners={})
    for corner in CORNERS:
        cards = prepare(pdk, args.output / corner, corner)
        report["corners"][corner] = {"cards": cards}
    if args.mirch:
        print("corner  ramp_ps  late_A_ps  late_B_ps     B-A_ps  spread_fs  faster")
        for corner in CORNERS:
            data = report["corners"][corner]
            folder = args.output / corner
            verify_binding(args.mirch, folder / "nand.mi", data["cards"])
            for ramp in (100, 300):
                data[f"{ramp}ps"] = compare(pdk, folder, corner, ramp, args)
    (args.output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        sys.exit(f"SKY130 study failed. {exc}")
