"""Compare compact signed-band folding against stationary noise at both input frequencies."""

import argparse
import json
import math
from pathlib import Path
import subprocess


def run(mirch, command, deck, error=None):
    proc = subprocess.run([mirch, *command, "-"], input=deck, capture_output=True,
                          text=True, timeout=90)
    row = json.loads(proc.stdout)
    if error is not None:
        if not proc.returncode or row["error"]["code"] != error:
            raise ValueError((command, error, row))
    elif proc.returncode:
        raise ValueError((command, row, proc.stderr))
    return row


def compare(mirch, model, flags, kind):
    # Gate impedance gives the BSIM4 induced gate noise a path to the drain.
    # The 10 GHz multiplier translates exactly -5 and +15 GHz to +5 GHz.
    # Only generator paths belonging to the selected transistor contribute.
    base = f"""Vgate drive 0 .8
Rg drive g 1k
Vdd vdd 0 .7
Rd vdd d 500
M1 d g 0 0 nch {model}
"""
    targets = {}
    for hz in ("5G", "15G"):
        ac = base.replace("0 .8", "0 .8 ac 1") + f".ac freq={hz}\n.measure x v(d) mag\n"
        report = run(mirch, ["noise", "--contributors", "--input", "Vgate", *flags], ac)
        targets[hz] = dict(zip(report["sources"], report["results"]["x"]["points"][0]["source_output_psd"],
                               strict=True))
    ramp = base + """Vlo lo 0 sin(0 1 10G)
Bmix out 0 V={V(d)*V(lo)}
.tran to=1n maxstep=.02p rtol=1e-5 atol=1e-8
"""
    probes = ["d", "out"]
    if kind == "bsim4_tnoimod1":
        # Extra source/drain nodes move both the gate contact and I(Vdd).
        # Since Vdd is ideal and Rd=500, the tap has the same small-signal
        # voltage as d for every transistor generator.
        ramp += "Btap tap 0 V={500*I(Vdd)}\n"
        probes.append("tap")
    worst = 0
    for probe in probes:
        cmd = ["pss", *flags, "--period", "100p", "--probe", probe, "--pnoise", "M1", "5G", "1"]
        run(mirch, cmd, ramp, "E_PSS")
        cmd.append("--frozen-compact-noise")
        record = run(mirch, cmd, ramp)
        if probe == "tap":
            assert math.isclose(record["mean_v"], record["states"]["d"]["mean"]-.7, abs_tol=1e-9)
            for terminal in ("drain", "source", "gate"):
                assert f"@M1[{terminal}]" in record["states"]
            cmd[cmd.index("--probe")+1] = "@M1[gate]"
            assert run(mirch, cmd, ramp)["probe"] == "@M1[gate]"
        report = record["pnoise"]
        assert report["compact_assumption"] == "frozen_bias"
        expected = {key for key in targets["5G"] if key.startswith("M1.")}
        if kind == "bsim4":
            assert targets["5G"]["M1.corl"] > 0
        for source in report["contributors"]:
            name = source["name"]
            expected.remove(name)
            assert source["spectrum"] == "frozen_bias"
            for k, band in enumerate(source["sidebands"], -1):
                hz = "15G" if k > 0 else "5G"
                factor = float(k == 0) if probe != "out" else .25*abs(k)
                target = targets[hz][name] * factor
                actual = band["re"]**2 + band["im"]**2
                if target:
                    worst = max(worst, abs(actual/target-1))
                if not math.isclose(actual, target, rel_tol=2e-6, abs_tol=1e-32):
                    raise ValueError((kind, probe, name, k, actual, target))
        assert not expected
    return worst


def ring(mirch):
    # Reuse the kick, Miller loads, wiring and initial conditions of the
    # asymmetric oscillator. Only the two channel models are replaced.
    source = Path(__file__).resolve().parents[2] / "tests/transient/ring.cir"
    lines = []
    for line in source.read_text().splitlines():
        if line.startswith(".model n "):
            line = ".model n nmos (level=54 version=4.8.3 vth0=.45 u0=.05 tnoimod=2)"
        if line.startswith(".model p "):
            line = ".model p pmos (level=54 version=4.8.3 vth0=-.45 u0=.025 tnoimod=2)"
        lines.append(line)
    deck = "\n".join(lines)+"\n"
    results = []
    for k in (1, 4, 8, 16):
        args = ["pss", "--rise", "a", ".9", "--warmup", "2n", "--phase-noise", "@all", "1Meg",
                str(k), "--frozen-compact-noise"]
        row = run(mirch, args, deck)
        noise = row["phase_noise"]
        assert not noise["large_phase_warning"]
        for suffix in (".1overf", ".corl"):
            assert sum(item["phase_rad2_per_hz"] for item in noise["contributors"]
                       if item["name"].endswith(suffix)) > 0
        results.append(dict(k=k, frequency_hz=row["frequency_hz"], dbc_per_hz=noise["ssb_dbc_per_hz"]))
    if abs(results[-1]["dbc_per_hz"]-results[-2]["dbc_per_hz"]) > .005:
        raise ValueError("Unresolved ring sidebands", results)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--osdi", type=Path, help="also check the CMG 111 module")
    parser.add_argument("--cmg107", type=Path, help="also check the CMG 107 OSDI module")
    parser.add_argument("--ring", action="store_true", help="also refine a free BSIM4 ring oscillator")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    bulk = "w=1u l=180n\n.model nch nmos (level=54 version=4.8.3 vth0=.4 u0=.05 tnoimod=2)"
    worst = {"bsim4": compare(args.mirch, bulk, [], "bsim4")}
    name = "bsim4_tnoimod1"
    contacts = bulk.replace("tnoimod=2", "tnoimod=1 rgatemod=1 rshg=10")
    worst[name] = compare(args.mirch, contacts, [], name)
    if args.osdi:
        fin = "l=30n nfin=2\n.model nch nmos (level=111 rdsmod=2)"
        worst["cmg111"] = compare(args.mirch, fin, ["--osdi", args.osdi], "cmg111")
    if args.cmg107:
        fin = "l=30n nfin=2\n.model nch nmos (level=107 rdsmod=0)"
        worst["cmg107"] = compare(args.mirch, fin, ["--osdi", args.cmg107], "cmg107")
    report = dict(max_relative_band_power_error=worst)
    if args.ring:
        report["ring"] = ring(args.mirch)
    if args.show:
        print(json.dumps(report, allow_nan=False))


if __name__ == "__main__":
    main()
