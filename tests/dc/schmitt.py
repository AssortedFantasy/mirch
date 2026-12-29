"""Optional ASAP7 6T Schmitt check using an all-corners process project."""
import json
from pathlib import Path
import subprocess
import sys


def path(binary, project, fins, step):
    start, stop = (0, .7) if step > 0 else (.7, 0)
    deck = f""".lib "{project / 'process.lib'}" tt
Vdd rail 0 .7
Vin in 0 0
Mn1 n in 0 0 nmos_rvt l=21n nfin=3
Mn2 out in n 0 nmos_rvt l=21n nfin=3
Mn3 rail out n 0 nmos_rvt l=21n nfin={fins}
Mp1 p in rail rail pmos_rvt l=21n nfin=3
Mp2 out in p rail pmos_rvt l=21n nfin=3
Mp3 0 out p rail pmos_rvt l=21n nfin={fins}
.dc Vin {start} {stop} {step}m
.measure y v(out)
"""
    proc = subprocess.run([binary, "--osdi", project / "process.osdi", "-"],
                          input=deck, text=True, capture_output=True, timeout=10)
    assert not proc.returncode, (fins, step, proc.stderr)
    points = json.loads(proc.stdout)["sweep"]["points"]
    assert len(points) == 1 + 700 // abs(step)
    # At fixed input, feedback to the conducting stack favors the
    # existing rail. Require opposite rails throughout 300..400 mV.
    outputs = {}
    for i, point in enumerate(points):
        mv = round(start*1000) + i*step
        assert abs(mv - point["value"]*1000) < 1e-9
        y = point["results"]["y"]["value"]
        if 300 <= mv <= 400:
            assert y > .65 if step > 0 else y < .05, (fins, step, mv, y)
        outputs[mv] = y
    values = list(outputs.values())
    assert outputs[0] > .69 and outputs[700] < .01
    assert all((b-a)*step <= 1e-8 for a, b in zip(values, values[1:]))
    return outputs


def run(binary, project):
    for fins in (2, 4, 8):
        for sign in (1, -1):
            fine = path(binary, Path(project).resolve(), fins, 5*sign)
            for step in (10, 20, 50, 100):
                coarse = path(binary, Path(project).resolve(), fins, step*sign)
                for mv, y in coarse.items():
                    assert abs(fine[mv]-y) < 1e-8, (fins, step*sign, mv, fine[mv], y)


if __name__ == "__main__":
    run(*sys.argv[1:])
