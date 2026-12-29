"""Check reference measurement integrity and generator reproducibility offline."""

import json
import math
from pathlib import Path
import runpy
import subprocess
import tempfile

from compare_runs import spreads
from reference import read_wave, scalar
from run_suite import HERE, check_result, read_mirch


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError(f"accepted bad {fn.__name__} input {args}")


def comparison():
    def report(t):
        row = dict(rc=1, status="incomplete", solve="ok", meets_spec=False,
                   results=dict(t_901=t, t_899=None), units=dict(t_899="s", t_901="s"))
        return dict(cases=[dict(deck="01/ota_large_cc.cir", sha256="a"*64, engines=dict(mirch=row))])

    a, b = report(41e-9), report(43e-9)
    result = spreads([a, b])
    assert result["readings"] == result["absent_crossings"] == 1
    assert math.isclose(result["by_unit"]["s"]["spread"], 2e-9)
    reject(spreads, [a, report(22e-9)])
    for change in [dict(error="E_STEP"), dict(rc=0), dict(units=dict(t_899="s", t_901="Hz")),
                   dict(results=dict(t_899=31e-9, t_901=43e-9))]:
        bad = report(41e-9)
        bad["cases"][0]["engines"]["mirch"].update(change)
        reject(spreads, [a, bad])
    b["cases"][0]["sha256"] = "b"*64
    reject(spreads, [a, b])
    reject(spreads, [a, dict(cases=[])])
    reject(spreads, [a, dict(cases=a["cases"]*2)])


def main():
    comparison()
    fabric = HERE / "05_mixed_rc_fabric"
    generate = runpy.run_path(str(fabric / "generate.py"))["build_fabric"]
    for case, cc, fins in (("coupled", 4., 1), ("shielded", .6, 4)):
        text = (fabric / f"fabric_{case}.cir").read_text()
        assert sum(line.startswith("M") for line in text.splitlines()) == 256
        assert generate(cc, fins) == text

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "trace"
        # Independent minima would give zero. The true minimum differential is -2.
        args = (path, "gear", ["v(p)", "v(n)"], {"to": "2n"},
                {"delta": (["v(p)", "v(n)"], {"min": ""})})
        data = "time v(p) v(n)\n0 2 0\n1e-9 0 2\n2e-9 2 2\n"
        path.write_text(data)
        assert read_wave(*args) == {"delta": -2}
        for bad in (data[:-9], data.replace("1e-9", "2e-9"),
                    data.replace("0 2 0", "0 nan 0"), data.replace("v(p)", "v(q)")):
            path.write_text(bad)
            reject(read_wave, *args)

        ac = (path, "xyce", ["v(z)"], {"freq": "1meg"}, {"mag": (["v(z)"], {"mag": ""})})
        path.write_text("FREQ,Re(V(Z)),Im(V(Z))\n1e6,3,4\n")
        assert read_wave(*ac) == {"mag": 5}
        path.write_text("FREQ,Re(V(Z))\n1e6,3\n")
        reject(read_wave, *ac)

    times, values = [0, 1, 2], [0, 4, 0]
    assert scalar(times, values, {"from": ".5", "to": "1.5", "min": ""}) == 2
    assert scalar(times, values, {"rise": "1", "level": "2"}) == .5
    assert scalar(times, values, {"integral": ""}) == 4
    assert scalar(times, values, {"fall": "1", "level": "-1"}) is None
    assert not check_result("ota_large_cc", dict(t_901=41e-9, t_899=None))
    reject(check_result, "ota_base", dict(t_901=21e-9, t_899=None))
    missing = dict(status="incomplete", solve="ok",
                   results={"t_899": {"status": "no_crossing_in_window", "unit": "s"}})
    proc = subprocess.CompletedProcess([], 1, json.dumps(missing))
    assert read_mirch(proc, ["t_899"], {}) == {"t_899": None}
    proc.returncode = 0
    reject(read_mirch, proc, ["t_899"], {})
    reject(check_result, "strongarm_asym", dict(vout_diff=0))
    reject(check_result, "pdn_ac", dict(zpdn_mag=0, zpdn_phase=math.nan))
    assert not check_result("pdn_damped_prbs", dict(vrail_min=1.1, vrail_max=1.4))
    assert not check_result("sc_dummy_tuned", dict(read_min=.595, read_max=.606))


if __name__ == "__main__":
    main()
