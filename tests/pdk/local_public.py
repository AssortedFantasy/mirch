"""Optional offline cross-check of local process imports against ngspice 47."""
import argparse
import json
from math import isclose
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT/"python")]
from mirch import ProcessCorners, study
from bench.gf180 import gf180
from bench.pdk import skyfamily, sky130


def run(*args):
    return json.loads(subprocess.check_output(args, text=True, timeout=60))


def process(source, cache, sky):
    """The ngspice path uses the original public X calls in both cases."""
    names = ["sky130_fd_pr__"+d for d in sky130.MODELS] if sky else ["nmos_3p3", "pmos_3p3"]
    corners = {"nominal": "tt" if sky else "typical", "slow": "ss"}
    profile = dict(engine="BSIM4", supply="1.8V" if sky else "3.3V",
                   length="150nm" if sky else "280nm",
                   corners={k: dict(file="views.lib", section=v) for k, v in corners.items()})
    devices = ("nmos", "pmos")
    widths = ("650nm", "1um") if sky else ("1um", "2um")
    if sky:
        # No edits to the model files or their relative includes.
        files = skyfamily.files(cache, devices=tuple(sky130.MODELS), corners=tuple(corners.values()))
        for path in files:
            dest = source/path
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(cache/path, dest)
        profile.update(units=dict(w="1um", l="1um"), scale="1um")
        for kind, model, width in zip(devices, names, widths, strict=True):
            profile[kind] = dict(wrapper=model, width=width, w="w", l="l", pins={k: k for k in "dgsb"})
    else:
        # GF180's statistical wrapper is not a deterministic native library.
        # The pinned adapter checks the X defaults against the original file.
        # Preserve these explicitly even where DC agrees with bare M defaults.
        gf180.files(cache)
        profile.update(units=dict(w="1m", l="1m"))
        for kind, width in zip(devices, widths, strict=True):
            profile[kind] = dict(wrapper=kind+"_unit", width=width, w="w", l="l",
                                 pins={key: key for key in "dgsb"})
    lines = []
    for section in corners.values():
        lines.append(".lib "+section)
        if sky:
            for suffix in (section+".corner", "mismatch.corner"):
                for device in sky130.MODELS:
                    lines.append(f'.include "{sky130.process_file(device, suffix)}"')
        else:
            lines.append(gf180.library(cache, section))
            fields = " ".join(f"{k}={v}" for k, v in gf180.LAYOUT.items())
            for kind, model in zip(devices, names, strict=True):
                lines += [f".subckt {kind}_unit d g s b w=10u l=280n",
                          f"M0 d g s b {model} w={{w}} l={{l}} {fields}", ".ends"]
        lines.append(".endl")
    (source/"views.lib").write_text("\n".join(lines)+"\n")
    file = source/"profile.json"
    file.write_text(json.dumps(profile, indent=2))
    return file, names, corners


def raw(ngspice, root, cache, sky, models, section, load, ratio):
    n, p = models
    if sky:
        rail, wn, wp, length, suffix = 1.8, .65, 1, ".15", ""
        imports = f'.option scale=1u\n.lib "../../source/views.lib" {section}'
    else:
        rail, wn, wp, length, suffix = 3.3, 1, 2, "280n", "u"
        imports = f""".include "{cache}/design.ngspice"
.param sw_stat_global=0 sw_stat_mismatch=0
.lib "{cache}/sm141064.ngspice" {section}"""
    header = f"""* Local process reference
{imports}
.temp 27
.option reltol=1e-8 abstol=1e-15 vntol=1e-10 trtol=1
"""
    def solve(name, circuit, commands):
        work = root/name
        work.mkdir()
        deck = header + circuit + ".control\nset numdgt=17\nset wr_singlescale\n" + commands + "quit\n.endc\n.end\n"
        (work/"check.cir").write_text(deck)
        proc = subprocess.run([ngspice, "-b", "-n", "check.cir"], cwd=work, timeout=60,
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if proc.returncode or "Error:" in proc.stdout:
            raise ValueError(proc.stdout[-1200:])
        def rows(path):
            return [list(map(float, line.split())) for line in (work/path).read_text().splitlines()]
        return rows

    # 1 ohm current-controlled transresistance observes the signed output
    # current as a voltage without changing the mirror loading.
    rows = solve("mirror", f"""Icurrent 0 feed 10u AC 1
Vsensor feed ref 0
Vbias copy 0 {rail/2}
Xref ref ref 0 0 {n} w={wn}{suffix} l={length}
Xcopy copy ref 0 0 {n} w={ratio*wn:g}{suffix} l={length}
Hout obs 0 Vbias 1
""", """op
wrdata op.dat v(ref) i(Vsensor) i(Vbias)
ac lin 1 1meg 1meg
wrdata ac.dat mag(i(Vbias))
noise v(obs) Icurrent dec 1 1k 1meg
setplot noise1
wrdata spectrum.dat onoise_spectrum
""")
    _, gate, ref, copy = rows("op.dat")[0]
    gain = rows("ac.dat")[0][1]
    psd = [a*a for f, a in rows("spectrum.dat")]
    rows = solve("inverter", f"""Vdd rail 0 {rail}
Vin input 0 pulse(0 {rail} 500p 50p 50p 2n 5n)
Xn out input 0 0 {n} w={wn}{suffix} l={length}
Xp out input rail rail {p} w={wp}{suffix} l={length}
Cload out 0 {load}f
""", """tran .5p 5n 0 .5p
wrdata wave.dat v(out) i(Vdd)
""")
    wave = rows("wave.dat")
    assert wave[0][0] == 0 and isclose(wave[-1][0], 5e-9)
    # Interpolate actual accepted points. Independently integrate I(Vdd).
    charge = 0.
    crossings = []
    for (t, v, i), (t2, v2, i2) in zip(wave, wave[1:]):
        charge += (i+i2)/2 * (t2-t)
        if min(v, v2) <= rail/2 < max(v, v2):
            crossings.append(t+(t2-t)*(rail/2-v)/(v2-v))
    fall, rise = crossings
    return dict(gate=gate, reference_current=ref, output_current=copy, gain=gain,
                fall_delay=fall-525e-12, rise_delay=rise-2575e-12, charge=charge, psd=psd)


def bare_control(m, source, ref, show):
    """A passing DC comparison can conceal the wrong diffusion defaults."""
    profile = dict(engine="BSIM4", supply="3.3V", length="280nm",
                   corners={"nominal": dict(file="bare.lib", section="typical")},
                   nmos=dict(model="nmos_3p3", width="1um"), pmos=dict(model="pmos_3p3", width="2um"))
    (source/"bare.json").write_text(json.dumps(profile))
    text = (source/"views.lib").read_text().split(".subckt", 1)[0] + ".endl\n"
    (source/"bare.lib").write_text(text)
    dst = source.parent/"bare"
    run(m, "pdk", "init", "local", dst, "--profile", source/"bare.json", "--json")
    dc = run(m, dst/"mirror.mi", "--experiment", "dc")["results"]["output_current"]["value"]
    edge = run(m, dst/"inverter.mi")["results"]
    delay, charge = edge["fall_delay"]["value"], edge["charge"]["value"]
    if show:
        print(json.dumps(dict(bare_output_current=dc, bare_fall_delay=delay, bare_charge=charge)))
    assert abs(dc-ref["output_current"]) < 1e-12
    assert delay-ref["fall_delay"] > 3e-12
    assert abs(charge-ref["charge"]) > 3e-15


def compare(args, cache, sky, root):
    m = args.mirch
    start = perf_counter()
    source = root/"source"
    source.mkdir()
    profile, names, corners = process(source, cache, sky)
    dst = root/"project"
    command = (m, "pdk", "init", "local", dst, "--profile", profile, "--all-corners", "--json")
    lock = run(*command)
    cold = perf_counter()-start
    assert lock == run(m, "pdk", "verify", dst, "--profile", profile, "--json")
    if args.keep:
        path = args.keep / ("sky130" if sky else "gf180")
        shutil.copytree(source, path/"source")
        shutil.copytree(dst, path/"project")
    inv, mirror = dst/"inverter.mi", dst/"mirror.mi"
    # Both edits cross corner boundaries. SkyWater's distinct includes
    # require a fresh path when switching sections.
    jobs, expected = [], []
    python_time = 0.
    for index, (alias, section) in enumerate(corners.items()):
        load, ratio = (5, 2) if index == 0 else (10, 1.5)
        edit = f"process.section={alias}"
        width = f"output.w={ratio*(650 if sky else 1000):g}nm"
        change = f"load.value={load}fF"
        folder = root/alias
        folder.mkdir()
        ref = raw(args.ngspice, folder, cache, sky, names, section, load, ratio)
        if not sky and index == 0:
            bare_control(m, source, ref, args.show)
        got = {}
        for path, changes in [(inv, [change]),
                              (mirror, ["--experiment", "dc", width]),
                              (mirror, ["--experiment", "small", width])]:
            row = run(m, path, edit, *changes, "--record")
            assert row["status"] == "ok"
            assert row["record"]["experiment"]["model_imports"]["process"]["section"] == alias
            expected.append(row["results"])
            jobs.append(f"{len(jobs)} {path.name} {edit} {' '.join(changes)}")
            got.update({k:v["value"] for k, v in row["results"].items() if k in ref})
        # A new study per distinct file closure. Resize inside one frozen
        # study, undo the edit, and compare with the fresh CLI answers.
        start = perf_counter()
        with study(mirror, mirch=m, experiment="dc", record=True) as design:
            first = design.edit("process.section", alias).ask()
            bound = ProcessCorners.bind(dst, first)
            resize = design.edit(*width.split("="))
            assert bound.ask(resize, alias).row["results"] == expected[-2]
            assert bound.ask(resize.experiment("small"), alias).row["results"] == expected[-1]
            assert bound.ask(design, alias).row["results"] == first.row["results"]
        python_time += perf_counter()-start
        noise = run(m, "noise", mirror, "--experiment", "small", "--input", "current",
                    "--band", "1kHz", "1MHz", "4", edit, width)
        got["psd"] = [p["output_psd"] for p in noise["results"]["gain"]["points"]]
        if args.show:
            print(json.dumps(dict(case=("sky130" if sky else "gf180")+" "+section,
                                  mirch=got, ngspice=ref, stability=noise["stability"]["status"])))
        for key in ("gate", "reference_current", "output_current", "gain"):
            assert isclose(got[key], ref[key], rel_tol=1e-5), (alias, key, got[key], ref[key])
        assert len(ref["psd"]) == 4
        for a, b in zip(got["psd"], ref["psd"], strict=True):
            assert isclose(a, b, rel_tol=1e-4), (alias, "psd", a, b)
        for key in ("fall_delay", "rise_delay"):
            assert abs(got[key]-ref[key]) < .2e-12, (alias, key, got[key], ref[key])
        assert isclose(got["charge"], ref["charge"], rel_tol=.005), (alias, "charge", got, ref)
    start = perf_counter()
    text = subprocess.check_output([m, "--stream", "--reuse", "--record"], cwd=dst,
                                   text=True, input="\n".join(jobs)+"\n", timeout=60)
    assert [json.loads(line)["results"] for line in text.splitlines()] == expected
    if args.show:
        print(json.dumps(dict(cold_setup_s=cold, six_edits_s=perf_counter()-start,
                              two_python_studies_s=python_time)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--ngspice", type=Path, required=True)
    parser.add_argument("--sky130", type=Path)
    parser.add_argument("--gf180", type=Path)
    parser.add_argument("--show", action="store_true")
    parser.add_argument("--keep", type=Path, metavar="NEW_DIRECTORY",
                        help="keep the profiles, source inputs and editable projects outside version control")
    args = parser.parse_args()
    args.mirch, args.ngspice = args.mirch.resolve(), args.ngspice.resolve()
    if not (args.sky130 or args.gf180):
        parser.error("provide a pinned cache with --sky130 or --gf180")
    if args.keep:
        args.keep.mkdir(parents=True)
    for sky, cache in ((True, args.sky130), (False, args.gf180)):
        if cache:
            with TemporaryDirectory() as tmp:
                compare(args, cache.resolve(), sky, Path(tmp))
