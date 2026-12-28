"""Reproduce the standalone census and three reviewed host experiments."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

from bench.first_use.survey import EXTENSIONS
from bench.first_use.workflows import get, run, verify
from tools.import_spice import plan
from tools.import_spice.host import review_sweep


MANIFEST = "a9fb1ee1ed7b6275b63a23ee5dd9495a2381bcb4d8e0b1deeceab2acb64d765c"
# Every entry describes a human decision tied to a pinned source line.
REVIEWS = {
    "various/param_sweep.cir": {
        12: "Apply R1 from 1 to 10 kOhm by 1 kOhm, restart each DC grid, collect v(2) in memory.",
    },
    "wave/rcsim.cir": {
        8: "Retain the real and imaginary parts of output 3 at all 50 points.",
        9: "Run once per grid point. Return dB for a 1 V drive, with no display clipping.",
    },
    "probe/ac-test.cir": {
        12: "Sense R2 alone with an ideal series ammeter, keep V(2), V(2,3) and V(3).",
        14: "Collect the complex resistance estimate and output magnitude in the host.",
    },
}
ORIGINAL = "xspice/original-examples/"
# Measured nodes, cycles, input offset. The last two circuits have a
# coupling capacitor and an output offset, one driving a finite load.
AMPLIFIERS = {
    ORIGINAL+"dot_model_ref.deck": (("2", "3"), 1, 1),
    ORIGINAL+"io_ordering.deck": (("2",), 1, 0),
    ORIGINAL+"long_names.deck": (("out_123456789_123456789_1234",), 2, 0),
    ORIGINAL+"mixed_case.deck": (("2",), 1, 0),
    ORIGINAL+"parsing.deck": (("2",), 1, 0),
    ORIGINAL+"xspice.deck": (("coll", "out"), 2, None),
    "xspice/various/xspice_c2.cir": (("aout", "coll"), 2, None),
}


def census(root):
    manifest = hashlib.sha256()
    statuses, selected = {}, {}
    for path in sorted(root.rglob("*")):
        if path.suffix.lower() not in EXTENSIONS or not path.is_file():
            continue
        name = path.relative_to(root).as_posix()
        source = path.read_bytes()
        digest = hashlib.sha256(source).hexdigest()
        manifest.update(f"{digest}  {name}\n".encode())
        if name in REVIEWS:
            selected[name] = source
        try:
            project = plan(source.decode("utf-8"))
        except UnicodeDecodeError:
            statuses[name] = "decode_error"
            continue
        statuses[name] = project.status
        if project.status == "ready":
            selected[name] = source
    if manifest.hexdigest() != MANIFEST:
        raise ValueError("expected the pinned first-use examples, manifest differs")
    ready = {name for name, status in statuses.items() if status == "ready"}
    if ready != AMPLIFIERS.keys():
        raise ValueError(f"review changed readiness of {sorted(ready ^ AMPLIFIERS.keys())}")
    return statuses, selected


def amplifier(binary, name, source):
    nodes, cycles, offset = AMPLIFIERS[name]
    duration = .002 if offset is None else .001
    times = [duration*k/128 for k in range(129)]
    measurements = "".join(f".measure q{j}_{k} v({node}) at={t:.12g}\n"
                           for j, node in enumerate(nodes) for k, t in enumerate(times))
    native = plan(source.decode()).native().removesuffix(".end\n")
    rows = run(binary, native + measurements, ["", "tran.rtol=1e-7 tran.atol=1e-10"])
    errors, samples = [], []
    for i, row in enumerate(rows):
        worst = 0.
        for j, node in enumerate(nodes):
            for k, t in enumerate(times):
                phase = math.tau*cycles*k/128
                if offset is None:
                    tau = 19350*1e-5
                    wt = math.tau*1000*tau
                    low = (math.sin(phase) + wt*(math.exp(-t/tau)-math.cos(phase)))/(1+wt**2)
                    target = 7.003 - 3.9*(math.sin(phase)-low)
                    if node == "coll" and name.endswith("xspice_c2.cir"):
                        target /= 1+3900/1e12
                else:
                    target = 10*(offset+math.sin(phase))
                y = get(row, f"q{j}_{k}", "V")
                worst = max(worst, verify(f"{name} {node} t={t}", y, target, [1.2e-4, 2e-6][i]))
                samples.append([i, node, t, y, target])
        errors.append(worst)
    return dict(max_error_V=errors, rows_grid_node_s_V_reference_V=samples)


def phasor(row, name):
    return complex(get(row, name+"_real", "V"), get(row, name+"_imag", "V"))


def translate(binary, source, span):
    job = subprocess.run([binary, "import", "-", "--strip-control", "--emit", "J1"],
                         input=source.decode(), text=True, capture_output=True, check=True, timeout=10)
    if "Omitted .control lines " + span not in job.stderr:
        raise ValueError(f"expected a warning for omitted control lines {span}")
    return job


def solve_grid(binary, job, *edits):
    case = subprocess.run([binary, "-", *edits], input=job.stdout, text=True,
                          capture_output=True, check=True, timeout=10)
    result = json.loads(case.stdout)
    if result["status"] != "ok":
        raise ValueError(result)
    return result["sweep"]["points"]


def native_divider(binary, source):
    """Replay the pinned divider via the CLI, with its resistor loop in Python."""
    job = translate(binary, source, "12-27")
    curve = []
    for r in range(1000, 10001, 1000):
        for k, point in zip(range(11), solve_grid(binary, job, f"R1.r={r}"), strict=True):
            verify("supply grid", point["value"], k/10, 1e-15)
            curve.append([r, point["value"], get(point["results"], "node_2")])
    error = max(verify(f"{r} Ohm {v} V", y, v/(1+r/1000), 1e-12) for r,v,y in curve)
    return dict(recipe=job.stdout, warning=job.stderr, rows_ohm_V_V=curve, max_error_V=error)


def reviewed(binary, name, source, digest):
    grid = review_sweep(source, expected_sha256=digest, external=REVIEWS[name])
    native = grid.native.removesuffix(".end\n")
    points = grid.points
    if name == "various/param_sweep.cir":
        expected = [k/10 for k in range(11)]
        settings = [(r*1000, v) for r in range(1,11) for v in points]
        edits = [f"R1.r={r*1000} {edit}" for r in range(1,11) for edit in grid.edits()]
        rows = run(binary, native, edits)
        curve = [[r, v, get(row,"node_2","V")] for (r,v), row in zip(settings, rows, strict=True)]
        error = max(verify(f"{r} Ohm {v} V", y, v/(1+r/1000), 1e-12) for r,v,y in curve)
        result = dict(rows_ohm_V_V=curve, max_error_V=error, native_grid=native_divider(binary, source))
    elif name == "wave/rcsim.cir":
        expected = range(20,1001,20)
        curve, errors = [], []
        job = translate(binary, source, "9-12")
        series = solve_grid(binary, job)
        for f, row, step in zip(points, run(binary,native,grid.edits()), series, strict=True):
            s = 1j*math.tau*f
            z = 1000+1/(s*1e-6)
            target = 1000/z/(1+200*(s*5e-6+1/z))
            y = phasor(row,"node_3")
            errors.append(verify(f"{name} {f} Hz", y, target, 1e-10))
            verify("native grid Hz", step["value"], f, 1e-10)
            verify("native plot", phasor(step["results"], "plot_8_1"), target, 1e-10)
            curve.append([f, y.real, y.imag, 20*math.log10(abs(y))])
        peak = max(curve, key=lambda row: row[3])
        result = dict(rows_Hz_re_V_im_V_dB=curve, max_error_V=max(errors), grid_peak_Hz=peak[0])
    else:
        expected = [10**(1+i/5) for i in range(16)]
        # This edit applies only to the hash-pinned divider. Preserve the
        # parallel capacitor across the original (2,3) pair.
        target = "R2 2 3 "
        if native.count(target) != 1:
            raise ValueError("expected exactly one R2 to insert the ammeter")
        native = native.replace(target, "Vmeter 2 sense 0\nR2 sense 3 ")
        native += ".measure i_real i(Vmeter) real\n.measure i_imag i(Vmeter) imag\n"
        curve, errors = [], []
        job = translate(binary, source, "14-19")
        series = solve_grid(binary, job)
        for f, row, step in zip(points, run(binary,native,grid.edits()), series, strict=True):
            z = 1/(.001 + 1j*math.tau*f*1e-6)
            target = z/(1000+2*z)
            upper, lower = phasor(row,"node_2"), phasor(row,"node_3")
            current = complex(get(row,"i_real","A"), get(row,"i_imag","A"))
            verify("upper", upper, 2*target, 1e-10)
            verify("lower", lower, target, 1e-10)
            verify("current", current, target/1000, 1e-13)
            verify("native grid Hz", step["value"], f, f*1e-12)
            r = step["results"]
            sensed = complex(get(r,"probe_12_1_real","A"), get(r,"probe_12_1_imag","A"))
            verify("native R2 current", sensed, target/1000, 1e-13)
            verify("native R2 impedance", phasor(r,"probe_12_2") / sensed, 1000, 1e-7)
            for label, voltage in (("probe_12_2",target), ("probe_12_3",target), ("probe_12_4",2*target)):
                verify(label, phasor(r,label), voltage, 1e-10)
            estimate = (upper-lower)/current
            errors.append(verify(f"{name} {f} Hz", estimate, 1000, 1e-7))
            curve.append([f, upper.real, upper.imag, lower.real, lower.imag,
                          current.real, current.imag, estimate.real, estimate.imag, abs(lower)])
        result = dict(rows_Hz_upper_lower_current_ohm_pairs_mag_V=curve, max_error_ohm=max(errors))
    if grid.unit == "Hz":
        result["native_grid"] = dict(recipe=job.stdout, warning=job.stderr, points=series)
    for actual, ref in zip(points, expected, strict=True):
        verify("original sweep grid", actual, ref, 1e-14*abs(ref))
    return dict(result, source_sha256=digest, decisions=grid.external, host_recipe=native)


def replay(root, binary):
    statuses, sources = census(root)
    pins = Path(__file__).resolve().parents[2]/"bench/first_use/profiles.sha256"
    hashes = {name: digest for digest,name in (r.split() for r in pins.read_text().splitlines())}
    return dict(manifest=MANIFEST, statuses=statuses,
                standalone={n: amplifier(binary,n,sources[n]) for n in AMPLIFIERS},
                reviewed={n: reviewed(binary,n,sources[n],hashes[n]) for n in REVIEWS})


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("examples", type=Path)
    cli.add_argument("--binary", type=Path, default=Path("out/mirch"))
    cli.add_argument("--details", type=Path)
    args = cli.parse_args()
    result = replay(args.examples, args.binary.resolve())
    if args.details:
        args.details.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
