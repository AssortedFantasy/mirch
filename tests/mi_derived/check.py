"""Independent RC timing and energy checks through the typed CLI."""

import json
import math
import pathlib
import subprocess
import sys

rail = pathlib.Path(__file__).with_name("rail.mi").read_text()
expected_interval = math.log(3) * 1e-6
per_volt2 = (math.exp(-0.25) - math.exp(-1.5)) * 1e-9


def run(source, *args, status="ok"):
    p = subprocess.run([sys.argv[1], "--mi", "-", *args], input=source,
                       capture_output=True, text=True)
    try:
        report = json.loads(p.stdout)
    except ValueError as exc:
        raise AssertionError((args, source, p.stdout, p.stderr)) from exc
    assert report["status"] == status and (p.returncode == 0) == (status == "ok"), (
        source, args, report, p.stderr)
    if status == "invalid":
        assert report["solve"] == "not_run" and report["error"]["code"] == "E_MEASURE", report
        return
    assert report["solve"] == "ok", report
    return report["results"]


def check(r, name, unit, value, tol=1e-11):
    actual = r[name]
    assert actual["status"] == "ok" and actual["unit"] == unit, actual
    assert math.isclose(actual["value"], value, rel_tol=tol), (name, actual, value)


for args, tolerance in [((), 1e-11), (("--generic",), 1e-5)]:
    r = run(rail, *args)
    check(r, "transition", "s", expected_interval, tolerance)
    check(r, "energy", "J", per_volt2, tolerance)
    check(r, "charge", "C", -per_volt2, tolerance)

# Device overrides need not agree with the threshold parameter.
r = run(rail, "drive.value=1.5V")
check(r, "transition", "s", math.log(1.25 / 0.75) * 1e-6)
check(r, "energy", "J", 1.5**2 * per_volt2)
r = run(rail.replace("elapsed(low, high)", "elapsed(high, low)"))
check(r, "transition", "s", -expected_interval)

# Reversing the source reference keeps physical delivery unchanged.
r = run(rail.replace("V(src, 0, supply)", "V(0, src, -supply)"))
check(r, "charge", "C", per_volt2)
check(r, "energy", "J", per_volt2)

# A capacitor above the rail drives the source. Net delivery is negative.
back = rail.replace("start=discharged", "start=state(store.v=2V)")
back = back.replace("rising=supply/4", "falling=7*supply/4").replace("rising=3*", "falling=5*")
check(run(back), "energy", "J", -per_volt2)

# Same charge, addressed through its containing component.
inside = """component Supply(out; level=1V) {
    drive = V(out, 0, level)
}
""" + rail.replace("drive = V(src, 0, supply)", "pad = Supply(out=src, level=supply)")
inside = inside.replace("delivered(drive,", "delivered(pad.drive,").replace("drive.p", "pad.drive")
check(run(inside), "energy", "J", per_volt2)
check(run(inside, "pad.level=1.5V"), "energy", "J", 1.5**2 * per_volt2)

# The fold path may renumber the source branch before measuring.
twins = rail + "\nnet twin\nfeed2 = R(src, twin, 1kOhm)\nstore2 = C(twin, 0, 1nF)\n"
check(run(twins, "--fold"), "energy", "J", 2 * per_volt2, 1e-5)

# Missing events have no numeric payload. Unrelated observations survive.
r = run(rail.replace("rising=3*supply/4", "rising=2V"), status="incomplete")
for name in ("high", "transition"):
    assert r[name]["status"] == "no_crossing_in_window" and "value" not in r[name], r
check(r, "energy", "J", per_volt2)

# Equal voltage, a plausible unit or the right numeric value proves too little.
other = rail + "\nnet aux\nspare = V(aux, 0, supply)\n"
for source in (
    other.replace("delivered(drive,", "delivered(spare,"),
    rail.replace("V(src, 0, supply)", "V(src, 0, pwl(0s, 1V, 3us, 2V))"),
    rail.replace("step.i(drive.p)", "step.v(src)"),
    rail.replace("delivered(drive,", "delivered(feed,"),
    rail.replace("elapsed(low, high)", "elapsed(low, charge)"),
    rail.replace("elapsed(low, high)", "elapsed(low, absent)"),
    rail.replace("elapsed(low, high)", "elapsed(low, transition)"),
    rail.replace("elapsed(low, high)", "elapsed(low, high=high)"),
    rail.replace("elapsed(low, high)", "elapsed(low, 1us)"),
):
    run(source, status="invalid")

# A late window can reverse the energy ordering. Add full-run delivery at
# request time and resolve the new charge observation by name.
rows = []
for ohms in (250, 1000):
    r = run(rail, f"feed.value={ohms}Ohm", "--ask", "total = delivered(drive, q_total)",
            "--ask", "q_total = integral(step.i(drive))")
    rows.append(r)
    tau = ohms * 1e-9
    check(r, "total", "J", 1e-9 * -math.expm1(-3e-6 / tau))
    check(r, "energy", "J", 1e-9 * (math.exp(-250e-9 / tau) - math.exp(-1.5e-6 / tau)))
fast, slow = rows
assert fast["energy"]["value"] < slow["energy"]["value"]
assert fast["total"]["value"] > slow["total"]["value"]
