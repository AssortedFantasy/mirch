"""Check active BSIM4 bins against fresh DC solves, optionally including ngspice 47."""
import argparse
import json
import math
from pathlib import Path
from functools import partial
import subprocess
import tempfile

# Two fingers. Total widths and both lengths sit on printed bin cuts.
GF = """* GF180MCU inverter at 27 C
.include process.inc
Vdd vdd 0 3.3
Vin in 0 1.5
Mn out in 0 0 nmos_3p3 w=.5u l=.5u nf=2
Mp out in vdd vdd pmos_3p3 w=1.2u l=.5u nf=2
Rload out 0 20k
.op
.measure vout v(out)
.measure idd i(Vdd)
.end
"""


def mirch(binary, *args, refuse=False):
    cmd = [binary, *args]
    p = subprocess.run(cmd, text=True, capture_output=True, timeout=30)
    if bool(p.returncode) != refuse:
        raise RuntimeError(f"{cmd}: {p.stderr[:500]} {p.stdout[:500]}")
    obj = json.loads(p.stdout)
    if not refuse and obj.get("status", "ok") != "ok":
        raise ValueError(f"{cmd}: {p.stdout[:500]}")
    return obj


def ngspice_reference(exe, work, key, value):
    # ngspice performs its own bin selection from the unpinned family.
    name, field = key.split(".")
    lines = []
    for line in GF.partition(".op")[0].splitlines():
        words = line.split()
        if words[0] == name:
            j, = [i for i, token in enumerate(words) if token.startswith(field+"=")]
            words[j] = f"{field}={value:.17g}"
            line = " ".join(words)
        lines.append(line.replace("process.inc", "ng.inc"))
    (work/"ref.cir").write_text("\n".join(lines) + """
.options reltol=1e-10 abstol=1e-17 vntol=1e-12
.control
set numdgt=17
set wr_singlescale
op
wrdata result v(out) i(vdd)
.endc
.end
""")
    data = work/"result"
    data.unlink(missing_ok=True)
    p = subprocess.run([exe, "-n", "-b", "ref.cir"], cwd=work, text=True,
                       capture_output=True, timeout=30)
    if p.returncode or not data.is_file() or "warning" in p.stderr.lower():
        raise RuntimeError(p.stderr[:500] + p.stdout[:500])
    _, vout, idd = map(float, data.read_text().split())
    return {"vout": vout, "idd": idd}


def clamp(binary, deck, vout):
    # With the inverter output clamped, measure the PMOS rail response
    # and total restoring conductance independently of any W/L derivative.
    probe = deck.with_name("clamped.cir")
    def measure(v, ac=False):
        probe.write_text(GF.partition(".op")[0] + f"Vclamp out 0 {v:.17g} ac 1\n" +
                         (".ac freq=1\n.measure rail i(Vdd) real\n.measure total i(Vclamp) real\n"
                          if ac else ".op\n.measure rail i(Vdd)\n.measure total i(Vclamp)\n"))
        r = mirch(binary, "--generic", probe)["results"]
        return {name:data["value"] for name,data in r.items()}

    samples = {"ac": measure(vout, ac=True)}
    for h in (100e-6, 10e-6):
        lo,hi = measure(vout-h), measure(vout+h)
        samples[f"dc_{h:g}V"] = {k:(hi[k]-lo[k])/(2*h) for k in lo}
    return samples


def verify(binary, deck, edits, step, reference=None, inverter=False):
    gradient = mirch(binary, "sensitivity", "--compact-geometry", "--json", deck, *edits)
    active = gradient.get("active_bins")
    if not active:
        raise ValueError(f"{deck} has no automatically selected BSIM4 bins")
    rows = []
    clamp_s = clamp(binary, deck, gradient["results"]["vout"]["value"]) if inverter else None
    for key in gradient["numerical_geometry"]:
        device = key.rsplit(".", 1)[0]
        if device not in active:
            continue
        nominal = gradient["parameters"][key]
        fixed = [edit for edit in edits if edit.split("=", 1)[0].lower() != key.lower()]
        observations = {"fresh": []}
        if reference:
            observations["ngspice"] = []
        for sign in (-1, 1):
            value = nominal*(1 + sign*step)
            args = [deck, *fixed, f"{key}={value:.17g}"]
            info = mirch(binary, "--inspect", *args)
            resolved = {d["name"]: d.get("model") for d in info["devices"]}
            if info["analysis"] != "op" or resolved[device] != active[device]:
                raise ValueError(f"{args} needs an .op deck and stable model. Try a smaller --step.")
            r = mirch(binary, "--generic", *args)
            observations["fresh"].append({k: v["value"] for k,v in r["results"].items()})
            if reference:
                observations["ngspice"].append(reference(key, value))
        for name, result in gradient["results"].items():
            predicted = nominal*result["derivatives"][key]
            slopes = {k:(hi[name]-lo[name])/(2*step) for k,(lo,hi) in observations.items()}
            row = dict(field=key, result=name, unit=result["unit"], adjoint=predicted, **slopes)
            row["direct_10ppm"] = all(math.isclose(predicted, x, rel_tol=1e-5) for x in slopes.values())
            if reference:
                assert math.isclose(slopes["fresh"], slopes["ngspice"], rel_tol=1e-6), row
            if clamp_s and device == "Mn" and name == "idd":
                # The NMOS has no direct Vdd connection. Its rail-current
                # derivative scales with the ratio of these two conductances.
                # Keep raw mismatches visible alongside the predicted effect.
                def ratio(g):
                    return g["rail"]/g["total"]
                adjusted = {k:predicted * ratio(g)/ratio(clamp_s["ac"])
                            for k,g in clamp_s.items() if k != "ac"}
                row["clamp_prediction"] = adjusted
                for expected in adjusted.values():
                    assert all(math.isclose(expected, x, rel_tol=1e-6) for x in slopes.values()), row
            else:
                assert row["direct_10ppm"], row
            rows.append(row)
    assert rows, deck
    print(json.dumps(dict(deck=deck.name, edits=edits, active_bins=active, fractional_step=step,
                          direct_10ppm=all(r["direct_10ppm"] for r in rows),
                          clamped_conductance_S=clamp_s, slopes_per_fraction=rows)))


def gf180(args, work):
    cards = (args.gf180/"process.inc").read_text()
    (work/"process.inc").write_text(cards)
    deck = work/"gf180.cir"
    deck.write_text(GF)
    reference = None
    if args.ngspice:
        # Remove only Mirch's selection directives. Keep declaration order.
        lines = [line for line in cards.splitlines(True) if not line.startswith(".bins ")]
        if any(not line.startswith((".model ", "*")) and line.strip() for line in lines):
            raise ValueError("Expected a flat generated GF180 model library")
        (work/"ng.inc").write_text("".join(lines))
        reference = partial(ngspice_reference, args.ngspice.resolve(), work)
    verify(args.mirch, deck, [], args.step, reference, inverter=True)
    # The effective cut lies near 499 nm. Verify the two cards separately.
    for width, suffix in [(498.9, ".1"), (499.1, ".5")]:
        info = mirch(args.mirch, "--inspect", deck, f"Mn.w={width}n")
        mn, = [d for d in info["devices"] if d["name"] == "Mn"]
        assert mn["model"] == "nmos_3p3"+suffix
    bad = mirch(args.mirch, "sensitivity", "--compact-geometry", "--json",
                deck, "Mn.w=499.02n", refuse=True)
    assert bad["error"]["code"] == "E_SENSITIVITY" and "bin boundary" in bad["error"]["message"]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mirch", type=Path)
    ap.add_argument("decks", type=Path, nargs="*", help="native .op decks")
    ap.add_argument("--set", action="append", default=[], help="parameter override on these decks")
    ap.add_argument("--step", type=float, default=.00025, help="fractional perturbation (default .00025)")
    ap.add_argument("--gf180", type=Path, help="GF180 typical directory prepared by pdk init")
    ap.add_argument("--ngspice", type=Path, help="also cross-check the GF180 fixture")
    args = ap.parse_args()
    if not 0 < args.step < 1:
        ap.error("--step must be a positive fraction less than 1")
    if not args.decks and not args.gf180:
        ap.error("provide a .op deck or --gf180")
    if args.ngspice and not args.gf180:
        ap.error("--ngspice requires --gf180")
    if args.gf180:
        with tempfile.TemporaryDirectory() as folder:
            gf180(args, Path(folder))
    for source in args.decks:
        verify(args.mirch, source, args.set, args.step)
