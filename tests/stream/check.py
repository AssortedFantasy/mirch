"""A side analysis must see exactly the binding that a scalar run would."""
import json
import math
from pathlib import Path
import subprocess
import sys

import client


ROOT = Path(__file__).resolve().parents[2]
MIRCH = Path(sys.argv[1]).absolute()


def stream(requests):
    result = subprocess.run([MIRCH, "--stream", "--reuse", "--record"], cwd=ROOT,
                            input=requests, capture_output=True, text=True, timeout=15)
    rows = list(map(json.loads, result.stdout.splitlines()))
    assert [r["case"] for r in rows] == [s.split()[0] for s in requests.splitlines()], result
    assert result.returncode == int(any(r["status"] != "ok" for r in rows)), result
    return rows


def main():
    ac, bias, noise, bad, ports, typo, missing, again = stream("""ac examples/filter.mi --experiment bandwidth
bias - --experiment bandwidth --bias dut.feed
noise - --experiment bandwidth --noise --input drive --observe amplitude
bad - --experiment bandwidth --ports --port out,0,50Ohm
ports - --experiment bandwidth drive.ac=0V --ports --port out,0,1kOhm
typo - --experiment bandwidth --bias --noise
missing - --experiment bandwidth --noise --input
again - --experiment bandwidth
""")
    assert again["results"] == ac["results"]
    assert bias["devices"]["dut.feed"]["terminals"]["p"]["i"] == 0
    assert noise["record"]["request"]["analysis"] == ["--noise", "--input", "drive",
                                                       "--observe", "amplitude"]
    assert "analysis" not in again["record"]["request"]
    point = noise["results"]["amplitude"]["points"][0]
    assert math.isclose(point["input_psd"], 4 * 1.380649e-23 * 300.15 * 1000)
    assert (bad["solve"], bad["error"]["code"]) == ("not_run", "E_PORT_DRIVE")
    for row in (ac, bias, noise, bad, ports, typo, missing, again):
        assert row["record"]["inputs"] == ac["record"]["inputs"]
    # At the RC pole the unloaded admittance is (1+j) / Z_ref.
    assert abs(complex(*ports["points"][0]["s"][0][0]) + 1j / (2+1j)) < 1e-14
    assert typo["error"]["code"] == missing["error"]["code"] == "E_OPTION"

    invalid, = stream("mixed examples/filter.mi --snapshot --experiment bandwidth --bias\n")
    assert invalid["error"]["code"] == "E_OPTION"

    # Compare every field, including scattering phases, against a fresh solve.
    rows = stream("""link tests/ports/line.cir --ports --port tx,0,50 --port rx,0,50 --linear 250Meg 1G 4
reversed - --ports --port 0,tx,75 --port rx,0,75 --freq 250Meg
bad - --ports --touchstone
repeat - --ports --port tx,0,50 --port rx,0,50 --linear 250Meg 1G 4
""")
    assert rows[2]["error"]["code"] == "E_OPTION"
    assert rows[0]["points"] == rows[-1]["points"]
    for row in (rows[0], rows[1]):
        args = row["record"]["request"]["analysis"]
        direct = json.loads(subprocess.check_output([MIRCH, "ports", "tests/ports/line.cir", *args[1:]],
                                                    cwd=ROOT, timeout=10))
        assert {k: row[k] for k in direct} == direct


if __name__ == "__main__":
    main()
    client.check()
