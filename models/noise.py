"""Compare compact-device noise powers with a separate ngspice 47 circuit solve."""

import argparse
import json
import math
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def run(path, cmd):
    result = subprocess.run(cmd, cwd=path, capture_output=True, text=True, timeout=30,
                            env=dict(os.environ, OMP_NUM_THREADS="1"))
    if result.returncode:
        raise ValueError(f"{cmd} returned {result.returncode}\n{result.stdout[:600]}{result.stderr[:600]}")
    diagnostics = result.stderr + (result.stdout if "-b" in cmd else "")
    allowed = {"Warning: Drain conductance reset to 1.0e3 mho.",
               "Warning: Source conductance reset to 1.0e3 mho."}
    for line in diagnostics.splitlines():
        if line.strip() not in allowed and any(word in line.lower() for word in
                                              ("warning", "error", "failed", "unrecognized")):
            raise ValueError(f"{cmd} reported {line}")
    return result.stdout


def circuit(model, gate, temp, reverse, pmos, extra, reference):
    # A finite gate impedance makes the relative phase of both correlated
    # paths observable at high frequency. Two identically sized devices
    # share a setup but have different biases and uncorrelated noise.
    sign = -1 if pmos else 1
    kind = "pmos" if pmos else "nmos"
    prefix = "M"
    pins = "0 g out 0" if reverse else "out g 0 0"
    if model == "psp":
        geometry = "w=1u l=130n"
        card = f"psp103va type={sign}"
        if not reference:
            card += " level=104 fixed_w=1u fixed_l=130n"
    elif model in ("107", "111"):
        geometry = "l=30n nfin=2"
        selector = f"type={sign}" if model == "111" else f"devtype={int(not pmos)}"
        card = f"bsimcmg_{model} {selector}" if reference else f"{kind} level={model}"
    else:
        geometry = "w=2u l=180n m=2"
        card = f"{kind} level=54 version={model}"
    if reference and model in ("psp", "107", "111"):
        prefix = "N"
    return f"""* Compact noise
.temp {temp}
Vsig in 0 {gate*sign} ac 1
Rg in g 400
Vdd rail 0 {1.2*sign}
Rd rail out 470
Vbias aux 0 {0.55*sign}
{prefix}dev {pins} test {geometry}
{prefix}aux out aux 0 0 test {geometry}
.model test {card} {extra}
"""


def check(args, root, model, extra, module=None):
    for gate, temp, reverse, pmos in [(1., 27, False, False), (.8, 85, True, False),
                                      (.95, -10, False, True), (.7, 45, True, True)]:
        label = f"{model} {extra} {gate=} {temp=} {reverse=} {pmos=}"
        with TemporaryDirectory(dir=root) as name:
            path = Path(name)
            setup, options = "", []
            if module:
                (path / "model.osdi").symlink_to(module.resolve())
                setup = "pre_osdi ./model.osdi"
                options = ["--osdi", "./model.osdi"]
            decks = [circuit(model, gate, temp, reverse, pmos, extra, ref) for ref in (False, True)]
            (path / "case.cir").write_text(decks[0]+".ac freq=1k\n.measure vout v(out) mag\n"
                                           ".measure idd i(Vdd) mag\n")
            ours = json.loads(run(path, [args.mirch, *options, "noise", "case.cir", "--input", "Vsig",
                                         "--contributors", "--sampled", "--band", "100", "1e11", "10"]))
            points = ours["results"]["vout"]["points"]
            currents = ours["results"]["idd"]["points"]
            if not module:
                keys = ["id", "1overf", "rd", "rs", "rg", "igs", "igd", "igb", "rbpb"]
                if model in ("4.7.0", "4.8.3"):
                    keys.append("corl")
                totals = ["onoise.mdev", "onoise.maux"]
                names = ["onoise.mdev."+key for key in keys]
            else:
                # The modules repeat labels such as id and shot. ngspice
                # exposes those under duplicate names. Compare their sums
                # through the device totals and individual unique labels.
                keys = {"107": ["flicker"], "111": ["1overf", "corl"],
                        "psp": ["flicker", "igig", "idid"]}[model]
                totals = ["onoise_ndev", "onoise_naux"]
                names = ["onoise_ndev_"+key for key in keys]
            columns = ["onoise_spectrum", "inoise_spectrum", *totals, *names]
            (path/"ng.cir").write_text(decks[1]+f""".option reltol=1e-8 abstol=1e-12 vntol=1e-10
.control
{setup}
set numdgt=17
set sqrnoise
noise v(out) Vsig dec 1 100 1e11 1
setplot noise1
set wr_singlescale
set wr_vecnames
wrdata result.dat {' '.join(columns)}
quit
.endc
.end
""")
            log = run(path, [args.ngspice, "-n", "-b", "ng.cir"])
            data = path / "result.dat"
            if not data.is_file():
                raise ValueError(f"{label} no reference results\n{log[:800]}")
            header, *rows = data.read_text().splitlines()
            if header.split() != ["frequency", *columns] or len(rows) != 10:
                raise ValueError(f"{label} incomplete reference {header}")
            for line, point, branch in zip(rows, points, currents, strict=True):
                reference = list(map(float, line.split()))
                source = dict(zip(ours["sources"], point["source_output_psd"], strict=True))
                # KCL at the AC-grounded supply predicts I(Vdd)=V(out)/470
                # for every transistor source, including after a contact rebind.
                for (key, power), current in zip(source.items(), branch["source_output_psd"], strict=True):
                    if key.startswith("M") and not math.isclose(power, 470**2*current, rel_tol=1e-7,
                                                                abs_tol=1e-36):
                        raise ValueError(f"{label} {key} at {point['hz']} Hz failed supply KCL")

                def total(prefix):
                    return math.fsum(v for k, v in source.items() if k.startswith(prefix))
                got = [point["hz"], point["output_psd"], point["input_psd"],
                       total("Mdev."), total("Maux.")]
                for key in keys:
                    got.append(total(f"Mdev.{key}[") if module else source.get("Mdev."+key, 0.))
                for col, x, y in zip(["frequency", *columns], got, reference, strict=True):
                    # The two hosts use slightly different Boltzmann
                    # constants for the external resistors only.
                    rtol = 1e-6 if col.endswith("_spectrum") else 5e-8
                    if not math.isfinite(y) or not math.isclose(x, y, rel_tol=rtol, abs_tol=1e-36):
                        raise ValueError(f"{label} at {point['hz']} Hz {col}: {x:.17g} vs {y:.17g}")


def invalid_flicker(args, root):
    # A negative power must be diagnosed at the requested frequency.
    text = circuit("4.8.3", 1., 27, False, False, "fnoimod=0 kf=-1e-25", False)
    path = Path(root) / "invalid.cir"
    path.write_text(text + ".ac freq=1k\n.measure vout v(out) mag\n")
    result = subprocess.run([args.mirch, "noise", path, "--input", "Vsig"], capture_output=True,
                            text=True, timeout=30)
    issue = json.loads(result.stdout).get("error", {})
    if (result.returncode == 0 or issue.get("code") != "E_NOISE_MODEL" or
            "1000" not in issue.get("message", "")):
        raise ValueError(f"expected invalid 1 kHz BSIM4 noise source, got {result.stdout[:400]}")


def local_reference(args, root, model, module):
    # Shift every electrical voltage by 1.2 V, leaving noise auxiliaries
    # at their own reference. A separate near-short forces a wide DC retry.
    if model == "psp":
        geom = "w=1u l=130n"
        card = "psp103va type=-1 level=104 fixed_w=1u fixed_l=130n swign=1"
    else:
        geom = "l=30n nfin=2"
        card = "pmos level=111 rdsmod=1 rgatemod=1 rgext=5 tnoimod=1"
    def points(common, contact):
        path = Path(root) / "shift.cir"
        path.write_text(f"""* A common-mode shift and a separate near-short
Vsrc x 0 {common}
Vsig in x -0.95 ac 1
Rg in g 400
Vdd rail x -1.2
Rd rail out 470
Mdev out g x x test {geom}
.model test {card}
{contact}
.ac freq=1k
.measure vout v(out) mag
""")
        data = json.loads(run(root, [args.mirch, "--osdi", module.resolve(), "noise", path,
                                     "--input", "Vsig", "--band", "100", "1e11", "10"]))
        return data["results"]["vout"]["points"]

    control = points(0, "")
    shifted = points(1.2, "Vtest hi 0 1.8\nRtiny hi h2 1m\nRbig h2 0 1Meg")
    for a, b in zip(control, shifted, strict=True):
        if not math.isclose(a["output_psd"], b["output_psd"], rel_tol=1e-11):
            raise ValueError(f"{model} common-mode dependence at {a['hz']} Hz")


def compare_inverter(label, ours, rows, report):
    """Check the process suites' complete voltage spectra at the same physical bias."""
    points = json.loads(ours)["results"]["vout"]["points"]
    if (rows[0].split() != ["frequency", "onoise_spectrum", "inoise_spectrum"] or
            len(rows) != 11 or len(points) != 10):
        raise ValueError(f"{label} missing inverter noise data")
    ref = [list(map(float, row.split())) for row in rows[1:]]
    actual = []
    for pt, expected in zip(points, ref, strict=True):
        values = [pt["hz"], pt["output_psd"], pt["input_psd"]]
        for key, a, b in zip(("Hz", "output", "input"), values, expected, strict=True):
            if a is None or not b > 0 or not math.isfinite(b) or not math.isclose(a, b, rel_tol=1e-8):
                raise ValueError(f"{label} at {pt['hz']} Hz {key}: {a} vs {b}")
        actual.append(values)
    if report:
        print(json.dumps(dict(noise=label, columns=["Hz", "output_V2_Hz", "input_V2_Hz"],
                              mirch=actual, ngspice=ref)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mirch", type=Path)
    p.add_argument("ngspice", type=Path)
    p.add_argument("--bsim4", action="store_true")
    for key in ("cmg111", "cmg107", "psp"):
        p.add_argument("--"+key, type=Path)
    args = p.parse_args()
    args.mirch = args.mirch.resolve()
    args.ngspice = args.ngspice.resolve()
    if not (args.bsim4 or args.cmg111 or args.cmg107 or args.psp):
        p.error("select --bsim4 or at least one trusted --cmg111/--cmg107/--psp module")
    with TemporaryDirectory() as root:
        if args.bsim4:
            invalid_flicker(args, root)
            check(args, root, "4.5.0", "tnoimod=1 rbodymod=1")
            check(args, root, "4.6.5", "fnoimod=0 kf=1e-25 ef=0.9 af=1.2")
            check(args, root, "4.7.0", "tnoimod=2")
            check(args, root, "4.8.3", "")
            check(args, root, "4.8.3", "tnoimod=2 rdsmod=1 rgatemod=3 rshg=2 igcmod=1 igbmod=1")
        if args.cmg111:
            local_reference(args, root, "111", args.cmg111)
            check(args, root, "111", "", args.cmg111)
            check(args, root, "111", "rdsmod=1 rgatemod=1 rgext=5 tnoimod=1", args.cmg111)
        if args.cmg107:
            check(args, root, "107", "", args.cmg107)
        if args.psp:
            local_reference(args, root, "psp", args.psp)
            check(args, root, "psp", "swign=1", args.psp)


if __name__ == "__main__":
    main()
