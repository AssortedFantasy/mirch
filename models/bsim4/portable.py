"""Offline BSIM4 smoke checks for a native solver or relocated kit, no simulator dependency."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent


def junctions(ask, cwd):
    # A 1 V AC drive on the bulk at zero bias gives Im(I) = omega*C
    # at each grounded sense source. Subtract the intrinsic response
    # using the same device with its junction capacitance densities off.
    card = ".model nch nmos (level=54 version=4.8.3{})\n"
    off = " cjs=0 cjd=0 cjsws=0 cjswd=0 cjswgs=0 cjswgd=0"
    native = """Vb b 0 0 ac 1
Vd d 0 0
Vs s 0 0
M1 d 0 s b nch l=180n {geometry}
.ac freq=1g
.measure drain i(Vd) imag
.measure source i(Vs) imag
"""

    def probe(geometry, drain, source, model=""):
        deck = native.format(geometry=geometry)
        full = ask(card.format(model) + deck)["results"]
        intrinsic = ask(card.format(model + off) + deck)["results"]
        for terminal, expected in (("drain", drain), ("source", source)):
            current = full[terminal]["value"] - intrinsic[terminal]["value"]
            ff = current / (2 * math.pi * 1e9) * 1e15
            assert math.isclose(ff, expected, rel_tol=1e-10), (geometry, model, terminal, ff, expected)
        return full

    # At 1 um per finger each gate edge or isolated outer end
    # contributes 0.5 fF. Zero DMCG and DMCI leave no bottom area.
    folded = probe("w=4u nf=4", 2, 3)
    probe("w=4u nf=4 min=1", 3, 2)
    probe("w=3u nf=3", 2, 2)
    probe("w=1u m=4", 4, 4)
    probe("w=4u nf=4 ad=0 as=0 pd=0 ps=0", 2, 2)
    # PERMOD=1 includes the gate edge. Add 0.5 fF per um².
    probe("w=4u nf=4 ad=1.2p as=1.2p pd=6u ps=6u", 3.6, 3.6)
    probe("w=1u m=4 ad=0.3p as=0.3p pd=1.5u ps=1.5u", 3.6, 3.6)
    # Two shared drains 0.2 um long. One shared source plus two
    # isolated 0.3 um ends give 0.8 um² and 3.6 um of outer wall.
    probe("w=4u nf=4", 2.6, 4.2, " dmcg=100n dmci=200n")

    # Importing the card into a checked MOS must preserve omitted fields.
    lib = cwd.resolve() / "geometry.lib"
    lib.write_text(card.format(""))
    checked = f'''models fab from {json.dumps(str(lib), ensure_ascii=False)}
net d, s, b
body = V(b, 0, 0V, ac=1V)
vd = V(d, 0, 0V)
vs = V(s, 0, 0V)
fet = MOS(d=d, g=0, s=s, b=b, model=fab.nch, w=4um, nf=4, l=180nm)
tone = ac(freq=1GHz)
drain = imag(tone.i(vd.p))
source = imag(tone.i(vs.p))
'''
    actual = ask(checked, "--mi")["results"]
    assert actual == folded, (actual, folded)


def check(solver, cwd):
    def ask(deck, *options):
        command = [solver, *options, "-"]
        result = subprocess.run(command, input=deck, cwd=cwd, capture_output=True,
                                text=True, env={"PATH": "/nonexistent"}, timeout=30)
        if result.returncode or result.stderr:
            raise ValueError(f"{command} failed: {result.stderr[:500]}\n{deck}")
        row = json.loads(result.stdout)
        assert row["status"] == "ok", row
        return row

    junctions(ask, cwd)
    mirror = (HERE/"mirror.cir").read_text()
    for version in ("4.5.0", "4.6.5", "4.7.0", "4.8.3"):
        deck = mirror.replace("level=54", f"level=54 version={version}")
        op = ask(deck)["results"]
        # Identical terminals give identical DC currents, even with channel
        # length modulation. The reference branch is driven by exactly 100 uA.
        bias = op["bias"]["value"]
        matched = ask(deck.replace("0.8 ac", f"{bias} ac"))["results"]
        assert math.isclose(matched["drain"]["value"], -100e-6, rel_tol=1e-8), (version, matched)
        circuit = deck.partition(".op")[0]
        sweep = ask(circuit + ".dc Vout 0.7999 0.8001 0.0001\n.measure d i(Vout)\n")
        left, center, right = (point["results"]["d"]["value"] for point in sweep["sweep"]["points"])
        assert math.isclose(center, op["drain"]["value"], rel_tol=1e-8), (version, center)
        # Compare the independent finite difference with the AC real part.
        ac = circuit + ".ac freq=1k\n.measure d i(Vout) "
        gain = ask(ac+"real\n")["results"]["d"]["value"]
        assert gain < 0 and math.isclose(gain, (right-left)/2e-4, rel_tol=1e-5), (version, gain)
        noise = ask(ac+"mag\n", "noise", "--input", "Vout")
        assert noise["noise_laws"] == [f"BSIM4 {version}"], noise
        point = noise["results"]["d"]["points"][0]
        assert point["output_psd"] > 0 and math.isclose(point["gain_real"], gain, rel_tol=1e-8), point

    # The closed gate pulse has returned to its initial bias. Internal
    # contacts must not create charge at external terminals.
    result = ask((HERE/"gate.cir").read_text())["results"]
    assert result["gate"]["value"] < -1e-15 and abs(result["closed"]["value"]) < 1e-18, result
    assert abs(sum(result[k]["value"] for k in ("closed", "d", "s", "b"))) < 1e-18, result

    # Gate feedthrough kicks the lightly loaded output beyond both
    # rails. Check those peaks as well as the two switching delays.
    inverter = (HERE/"inverter.cir").read_text()
    inverter = inverter.replace("l=180n", "l=180n nrd=1 nrs=1").replace(
        "level=54", "level=54 version=4.8.3 rgatemod=3 rbodymod=1 rdsmod=1 rsh=25 rshg=7")
    inverter = inverter.replace("maxstep=1p", "maxstep=20p")
    trial = ask(inverter.replace(".tran ", ".tran method=bdf maxsteps=1100 "))
    fine = ask(inverter.replace(".tran ", ".tran method=trap ").replace(
        "rtol=1e-5 atol=1e-8", "rtol=1e-6 atol=1e-9"))
    assert trial["stats"]["peak_order"] == 5, trial
    result = trial["results"]
    assert 500e-12 < result["fall_time"]["value"] < 1e-9, result
    assert 2.05e-9 < result["rise_time"]["value"] < 2.5e-9, result
    assert result["peak"]["value"] > 1.2 and result["trough"]["value"] < 0, result
    assert result["charge"]["value"] < 0, result
    for name, budget in (("fall_time", .2e-15), ("rise_time", .2e-15), ("charge", .15e-18),
                         ("peak", 10e-6), ("trough", 10e-6)):
        a, b = result[name]["value"], fine["results"][name]["value"]
        assert abs(a-b) < budget, (name, a, b, budget)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="BSIM4 portability µ ") as tmp:
        check(Path(sys.argv[1]).resolve(), Path(tmp))
