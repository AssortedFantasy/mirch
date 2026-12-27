"""Check agreement of two streams and independently classify each reply."""

import json
import subprocess

from check import DECK, MIRCH, exact


def stream(text, *flags):
    run = subprocess.run([MIRCH, "--stream", *flags], cwd=DECK.parent, input=text,
                         text=True, capture_output=True, timeout=20)
    if run.returncode:
        raise AssertionError(run.stderr[:500])
    for line in run.stdout.splitlines():
        row = json.loads(line)
        del row["stats"]
        yield row


def replay():
    cases = [(r, rail) for r in (500, 1000) for rail in (0, 12, 48, 400)] * 64
    lines = [f"c{i} {DECK.name} Rf.r={r} Vbus.dc={rail}\n"
             for i, (r, rail) in enumerate(cases)]
    text = "".join(lines)
    wrong = []
    for i, ((r, _), fresh, cached) in enumerate(zip(
            cases, stream(text), stream(text, "--reuse"), strict=True)):
        if fresh != cached or fresh["case"] != f"c{i}" or fresh["status"] != "ok":
            raise AssertionError(f"{lines[i]}reload {fresh}\nreuse {cached}")
        early, trip = exact(r)
        for name, target, limit in (("early", early, 24e-6), ("trip", trip, 208e-9)):
            value = fresh["results"][name]["value"]
            if (value <= limit) != (target <= limit):
                wrong.append(f"{lines[i]}{name} returned {value:.17g}, expected {target:.17g}")
    if wrong:
        raise AssertionError(f"Streams agree but {len(wrong)} classifications are wrong.\n{wrong[0]}")


if __name__ == "__main__":
    replay()
