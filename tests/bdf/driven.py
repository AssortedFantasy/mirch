"""Optional check of automatic BDF on switching chains with mixed loads."""
import json
from pathlib import Path
import subprocess
import sys
import time

EXE = Path(sys.argv[1] if len(sys.argv)>1 else "out/mirch").resolve()


def design(stages, variant):
    supply = "Vdd rail 0 1.8"
    if variant == "package":
        supply = "Vdd src 0 1.8\nLpkg src rail 100p"
    lines = [supply,
             "Vin a0 0 pulse(0 1.8 50p 30p 30p 1.8n 4n)",
             ".model n nmos(vto=.45 kp=180u lambda=.05 cgd=.3f cgs=.7f)",
             ".model p pmos(vto=-.45 kp=90u lambda=.05 cgd=.3f cgs=.7f)"]
    for i in range(stages):
        lines.extend([f"Mn{i} a{i+1} a{i} 0 0 n w=1u l=180n",
                      f"Mp{i} a{i+1} a{i} rail rail p w=2u l=180n",
                      f"C{i} a{i+1} 0 5f"])
    if variant == "buffer":
        lines.extend([f"Ecopy y 0 a{stages} 0 1", "Rload y 0 1k"])
    if variant == "diode":
        lines.extend([f"Dclamp 0 a{stages} esd", ".model esd d(is=1f cjo=50f rs=10)"])
    lines.extend([".tran to=3.6n maxstep=10p rtol=1e-4 atol=1e-7",
                  f".measure edge v(a{stages}) rise=1 level=.9",
                  f".measure end v(a{stages}) at=3.6n",
                  ".measure charge i(Vdd) integral"])
    return "\n".join(lines)+"\n"


def trial(stages, variant, method):
    start = time.perf_counter()
    text = design(stages, variant)
    args = [] if method == "bdf" else ["tran.method=sdirk2"]
    p = subprocess.run([EXE, "-", *args], text=True, capture_output=True, input=text, timeout=30)
    row = json.loads(p.stdout)
    assert not p.returncode and row["status"] == "ok", (text, row)
    assert row["stats"]["method"] == method, row
    result = {k: v["value"] for k, v in row["results"].items()}
    assert 50e-12 < result["edge"] < 1.85e-9 and abs(result["end"]) < 1e-6 and result["charge"] < 0
    print(json.dumps(dict(stages=stages, variant=variant, method=method,
                          steps=row["stats"]["steps"], seconds=time.perf_counter()-start, **result)))
    return result


for stages, variant in ((20, "bare"), (40, "bare"), (40, "buffer"), (40, "package"), (40, "diode")):
    a, b = (trial(stages, variant, method) for method in ("bdf", "sdirk2"))
    assert abs(a["edge"]-b["edge"]) < 20e-15 and abs(a["charge"]-b["charge"]) < 25e-18, (a,b)
    if variant == "bare":
        baseline = a
    if variant == "buffer":
        # A unilateral observer cannot change the loaded chain.
        assert abs(a["edge"]-baseline["edge"]) < 1e-16
        assert abs(a["charge"]-baseline["charge"]) < 1e-18
