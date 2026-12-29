"""Compare behavioral controls with I*R for floating and grounded outputs."""

import itertools
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def stages(gain):
    yield f"Eout out REF tap bus {gain}", 1
    yield f"Gout REF out tap bus {gain/1000}", 1
    for drop in ("v(tap,bus)", "(v(tap)-v(bus))", "(v(tap)+-v(bus))"):
        x = f"{gain}*{drop}"
        yield f"Bout out REF v={{{x}}}", 1
        yield f"Bout REF out i={{{gain/1000}*{drop}}}", 1
        yield f"Bout out REF v={{tanh({x})}}", math.tanh(1)
        yield f"Bout out REF v={{if({drop}>{0.8/gain},1,0)}}", 1
        yield f"Bout out REF v={{sgn({drop})}}", 1
        yield f"Bout out REF v={{atan({x})}}", math.atan(1)


def circuits():
    for bus, amps, ohms in itertools.product((0, 1, 48, 400, -400), (1e-6, .001, 1), (1e-6, .001, 1)):
        drop = amps * ohms
        drivers = (f"Iin bus tap {amps}", f"Vin tap bus {drop}",
                   f"Vctl ctl 0 1\nGin bus tap ctl 0 {amps}",
                   f"Bin bus tap i={{{amps}}}",
                   f"Vctl ctl 0 1\nEin tap bus ctl 0 {drop}")
        for driver, ref, (law, target) in itertools.product(drivers, ("0", "bus"), stages(1/drop)):
            yield f"""Vbus bus 0 {bus}
{driver}
Rin tap bus {ohms}
{law.replace("REF", ref)}
Rout out {ref} 1k
.op
.measure drop v(tap,bus)
.measure sensed v(out,{ref})
.measure branch i(Rin)
""", dict(drop=drop, branch=amps, sensed=target)


def sweep(binary, directory):
    # Reuse the same stream for the campaign, with an independent deck
    # for each case. Keep the first bad deck available in the failure.
    decks = list(circuits())
    for i, (deck, _) in enumerate(decks):
        (directory / f"{i}.cir").write_text(deck)
    requests = "".join(f"{i} {i}.cir\n" for i in range(len(decks)))
    run = subprocess.run([binary, "--stream"], cwd=directory, text=True,
                         input=requests, capture_output=True)
    failed = wrong = 0
    first = None
    for i, ((deck, expected), text) in enumerate(zip(decks, run.stdout.splitlines(), strict=True)):
        row = json.loads(text)
        assert int(row["case"]) == i
        if row["status"] != "ok":
            failed += 1
            first = first or (deck, row["error"])
        else:
            actual = {k: v["value"] for k, v in row["results"].items()}
            if any(not math.isclose(actual[k], v, rel_tol=1e-7) for k, v in expected.items()):
                wrong += 1
                first = first or (deck, expected, actual)
    if first:
        raise AssertionError(f"{len(decks)} cases, {failed} refusals, {wrong} wrong\n"
                             + "\n".join(map(str, first)))
    run.check_returncode()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        sweep(Path(sys.argv[1]).resolve(), Path(directory))
