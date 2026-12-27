"""Cold worker. The parent clock includes Python startup, input and output."""
import json
import math
import re
import resource
import subprocess
import sys
import tempfile
from pathlib import Path

from grid import grid


def spice(engine, width, deck):
    lines = deck.splitlines()
    probe = f"n{width*(width-1) + width//3}"
    ports = [s.split() for s in lines if s.startswith("Rmesh")]
    text = ["Unit mesh, one open", *lines[:2]]
    for k, (_, a, b, _) in enumerate(ports, 1):
        # The two-port controlled current is exactly (va-vb)/1 ohm.
        # A zero transconductance is an exact open, without a large R.
        gain = "1" if engine == "ngspice" else f"{{if(defect=={k},0,1)}}"
        text.append(f"G{k} {a} {b} {a} {b} {gain}")
    if engine == "ngspice":
        measure = ["op", f"print v({probe})", "destroy all"]
        text += [".options klu", ".control", "set numdgt=17", *measure]
        for k in range(1, len(ports)+1):
            text += [f"alter @g{k}[gain]=0", *measure, f"alter @g{k}[gain]=1"]
        text += ["quit", ".endc"]
    else:
        # Force a parameter update on the first step, including the nominal.
        text += [".param defect=-1", f".dc defect 0 {len(ports)} 1",
                 f".print DC FORMAT=CSV PRECISION=17 {{defect}} v({probe})"]
    return "\n".join(text + [".end", ""]), probe, [row[0] for row in ports]


def run(engine, width, exe):
    deck = grid(width)
    reference = engine in ("ngspice", "xyce")
    if reference:
        deck, probe, names = spice(engine, width, deck)
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "mesh.cir"
        path.write_text(deck)
        if reference:
            args = ["-n", "-b"] if engine == "ngspice" else []
        else:
            args = ["--fault", "open", "--fault-prefix", "Rmesh"]
            if engine != "bound":
                args.append("--" + engine)
        p = subprocess.run([exe, *args, "mesh.cir"], text=True, cwd=work,
                           capture_output=True, timeout=120)
        rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        if p.returncode:
            raise RuntimeError((p.stderr + p.stdout)[:600])
        if not reference:
            data = json.loads(p.stdout)
            f = data["fault"]
            if data["status"] != "ok" or f["candidates"] != 2*width*(width-1):
                raise RuntimeError(data)
            return dict(peak_kib=rss, witness=f["witness"], nominal=f["nominal_V"],
                        edited=f["edited_V"], interval=f["worst_abs_V"], stats=data["stats"])
        if engine == "ngspice":
            if "Using KLU" not in p.stdout or "error" in p.stderr.lower():
                raise RuntimeError(p.stderr[:300] or "KLU missing")
            values = [float(s) for s in re.findall(r"^v\(" + probe + r"\)\s*=\s*(\S+)", p.stdout, re.M)]
        else:
            csv = (Path(work) / "mesh.cir.csv").read_text().splitlines()
            rows = [tuple(map(float, s.split(","))) for s in csv[1:]]
            if [k for k, value in rows] != list(range(len(names)+1)):
                raise RuntimeError("missing or misordered DC sweep steps")
            values = [value for k, value in rows]
        if len(values) != len(names)+1 or not all(map(math.isfinite, values)):
            raise RuntimeError(f"expected {len(names)+1} finite results, read {len(values)}")
        winner = max(range(1,len(values)), key=lambda k: abs(values[k]-values[0]))
        return dict(peak_kib=rss, witness=names[winner-1], nominal=values[0],
                    edited=values[winner], steps=len(values))


if __name__ == "__main__":
    print(json.dumps(run(sys.argv[1], int(sys.argv[2]), sys.argv[3]), allow_nan=False))
