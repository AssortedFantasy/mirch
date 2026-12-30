"""Compare fast winding samples and a slow output under tolerance refinement."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import random
import subprocess

HERE = Path(__file__).resolve().parent
# Representative fast node and transient duration in microseconds.
CASES = {"q06": ("p1", 60), "q07": ("s", 100), "q20": ("s1", 150),
         "q21": ("sa", 150), "y02": ("s", 60), "y15": ("s1", 60)}


def compare(case, binary):
    node, stop = CASES[case]
    directory = HERE if case.startswith("q") else HERE.parent / "yotta"
    path, = (directory / "cases").glob(case[1:] + "_*.cir")
    # A regular grid could land at the same carrier phase on every cycle.
    ticks = sorted(random.Random(700).sample(range(1, stop*10000), 155))
    samples = [f".measure z{k} v({node}) at={t*100}p" for k, t in enumerate(ticks)]
    deck = path.read_text().replace(".end", "\n".join([*samples, ".end"]))

    def run(*settings):
        result = subprocess.run([binary, "run", "-", "--json", *settings], input=deck,
                                text=True, capture_output=True, timeout=180)
        if result.returncode:
            raise RuntimeError(f"{case} {settings}: {result.stderr or result.stdout}")
        data = json.loads(result.stdout)
        return data["stats"]["steps"], data["results"]

    steps, base = run()
    refined, tight = run("tran.rtol=5e-7", "tran.atol=5e-10", "tran.maxsteps=4500000")

    def delta(name):
        return abs(base[name]["value"] - tight[name]["value"])

    errors = [delta(f"z{k}") for k in range(len(ticks))]
    peak = max(range(len(ticks)), key=errors.__getitem__)
    return dict(case=case, node=node, steps=steps, refined_steps=refined,
                output_delta_V=delta("vo"), sample_rms_delta_V=math.hypot(*errors)/math.sqrt(len(errors)),
                worst_delta_V=errors[peak], worst_time_s=ticks[peak]*1e-10)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--case", choices=CASES, action="append")
    args = parser.parse_args()
    with ThreadPoolExecutor(args.jobs) as pool:
        for result in pool.map(lambda c: compare(c, args.mirch.resolve()), args.case or CASES):
            print(json.dumps(result, allow_nan=False), flush=True)
