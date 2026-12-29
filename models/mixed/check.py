"""Compare the coupled BSIM4 and BSIM-CMG buffer with ngspice 47."""
import argparse
from itertools import pairwise
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from models.mixed import continuation, replicas
from models.osdi.check import compare, ngspice, run, solve

WAVE = (HERE/"buffer.cir").read_text()
CIRCUIT = WAVE.partition(".tran")[0]
PROBES = dict(mid="v(mid)", out="v(out)", bulk="i(vbulk)", fin="i(vfin)")
LIMITS = dict(driver_fall=1e-13, output_rise=1e-13, output_fall=1e-13,
              driver_rise=1e-13, bulk_charge=5e-18, fin_charge=5e-18)


def reference(text):
    return (text.replace("Mfn ", "Nfn ").replace("Mfp ", "Nfp ")
            .replace("nmos (level=111", "bsimcmg_111 (type=1")
            .replace("pmos (level=111", "bsimcmg_111 (type=-1"))


def binding(args, path, ac):
    # Force both families to change private topology and exercise patch,
    # rebind, setup failure after the first family and snapshot recovery.
    ac = (".param sheet=10 series=1\n" +
          ac.replace("rsh=10", "rsh={sheet}").replace("rdsmod=1", "rdsmod={series}"))
    (path/"ac.cir").write_text(ac)
    cmd = [args.mirch,"--osdi",args.model]
    inspect = json.loads(run(path,[*cmd,"--inspect","ac.cir"]))
    pins = {d["name"]: d["internal_nodes"] for d in inspect["devices"] if "level" in d}
    if ([len(pins[d]) for d in ("Mfn","Mbp","Mfp","Mbn")] != [3,2,3,2]
            or len({p for group in pins.values() for p in group}) != 10):
        raise ValueError(f"private nodes {pins}")
    edits = ["","Vin.dc=0.4","sheet=0","series=2","Mfp.nfin=7 Mbp.w=3u",
             "Mfn.l=0.1n","","Cload.c=3f",""]
    script = "".join(f"r{i} {'-' if i else 'ac.cir'} {s}\n" for i,s in enumerate(edits))
    result = subprocess.run([*cmd,"--batch","--reuse"],cwd=path,input=script,text=True,
                            capture_output=True,timeout=30)
    rows = list(map(json.loads,result.stdout.splitlines()))
    if result.returncode != 1 or len(rows) != len(edits):
        raise ValueError(f"unexpected batch status {result.returncode} {result.stderr[:500]}")
    for row,edit in zip(rows,edits):
        if edit == "Mfn.l=0.1n":
            if row["status"] != "invalid" or row["error"]["code"] != "E_OSDI":
                raise ValueError(f"invalid CMG instance accepted {row}")
            continue
        fresh = solve(args,path,ac,*edit.split())
        replay = {name: r["value"] for name,r in row["results"].items()}
        if replay != fresh:
            raise ValueError(f"changed answer on {edit!r} {fresh} vs {replay}")


def bias(args,path,temp):
    base = "\n".join("Vin in 0 0.41 ac 1" if line.startswith("Vin ") else line
                     for line in CIRCUIT.splitlines()) + "\n"
    base = f".temp {temp}\n" + base
    op = base + ".op\n" + "".join(f".measure {k} {v}\n" for k,v in PROBES.items())
    ac = base + ".ac freq=1G\n" + "".join(f".measure {k}{m} {v} {m}\n"
         for k,v in PROBES.items() for m in ("real","imag"))
    binding(args,path,ac)
    ours = solve(args,path,op) | solve(args,path,ac)
    show = "print " + " ".join(PROBES.values())
    log = ngspice(args,path,reference(base) + ".options reltol=1e-9 vntol=1e-10 abstol=1e-14",
                  f"op\n{show}\nac lin 1 1e9 1e9\n{show}")
    ref = {}
    for key,probe in PROBES.items():
        dc,pair = [s.split(" = ")[1] for s in log.splitlines() if s.startswith(probe+" = ")]
        ref[key] = float(dc)
        ref[key+"real"],ref[key+"imag"] = map(float,pair.split(","))
    if args.report:
        print(json.dumps(dict(temp_c=temp,dc_ac=ours,ngspice=ref)))
    compare("DC and 1 GHz",ours,ref,
            {k: 1e-9 if k.startswith(("mid","out")) else 1e-12 for k in ours})


def wave(args,path,step_fs,temp,circuit=CIRCUIT,method="gear"):
    # Tight LTE control can collapse ngspice's timestep at PULSE corners
    # even as the step ceiling is reduced. Use a fixed, explicit TRTOL
    # and require agreement under both grid and method changes below.
    deck = (f".temp {temp}\n" + reference(circuit)
            + f".options method={method} maxord=2 trtol=100 reltol=1e-7 "
            f"abstol=1e-13 vntol=1e-9 chgtol=1e-22\n.tran {step_fs}f 850p 0 {step_fs}f")
    data = path/"wave.dat"
    data.unlink(missing_ok=True)
    try:
        ngspice(args,path,deck,"set wr_singlescale\nset wr_vecnames\nrun\nwrdata wave.dat "
                + " ".join(PROBES.values()), strict=True)
        return read_wave(data, step_fs)
    except (ValueError, OSError, subprocess.SubprocessError) as error:
        raise ValueError(f"ngspice {method} {step_fs} fs at {temp} C: {error}") from error


def read_wave(data, step_fs):
    header, *lines = data.read_text().splitlines()
    rows = [list(map(float,line.split())) for line in lines]
    if (header.lower().split() != ["time",*PROBES.values()] or not rows
            or any(len(r) != 1+len(PROBES) or not all(map(math.isfinite,r)) for r in rows)
            or rows[0][0] != 0 or abs(rows[-1][0]-850e-12) > 1e-21
            or any(not 0 < b[0]-a[0] <= step_fs*1e-15+1e-21 for a,b in pairwise(rows))):
        raise ValueError("incomplete, nonfinite, unordered or underresolved mixed reference")
    def edges(i):
        return [a[0]+(b[0]-a[0])*(0.4-a[i])/(b[i]-a[i]) for a,b in pairwise(rows)
                if a[i] < 0.4 <= b[i] or a[i] > 0.4 >= b[i]]
    def charge(i):
        return math.fsum((b[0]-a[0])*(a[i]+b[i])/2 for a,b in pairwise(rows))
    fall,rise = edges(1)
    up,down = edges(2)
    if not (rows[0][1] > .4 > rows[0][2] and rows[-1][1] > .4 > rows[-1][2]
            and 100e-12 < fall < up < 480e-12 < rise < down):
        raise ValueError("unexpected buffer polarity or edge order")
    bulk, fin = charge(3), charge(4)
    if not bulk < 0 or not fin < 0:
        raise ValueError("unexpected signed supply charge")
    return dict(driver_fall=fall,driver_rise=rise,output_rise=up,output_fall=down,
                bulk_charge=bulk,fin_charge=fin)


def references(args, path, temp, circuit=CIRCUIT, elapsed=None):
    # Every run must finish, including the separate integration method.
    results = {}
    for label, method, step_fs in (("ngspice", "gear", 150), ("ngspice_fine", "gear", 50),
                                   ("ngspice_trap", "trap", 25)):
        start = time.perf_counter()
        results[label] = wave(args, path, step_fs, temp, circuit, method)
        if elapsed is not None:
            elapsed[label] = time.perf_counter() - start
    compare("ngspice refinement", results["ngspice"], results["ngspice_fine"], LIMITS, .2)
    compare("ngspice Gear vs trapezoidal", results["ngspice_fine"], results["ngspice_trap"], LIMITS, .2)
    return results


def charge_kink(args, path):
    # Compare transient KCL against a static endpoint difference measured by
    # bench/compiler_jit/taylor.c. CAPMOD=0 changes its charge slope inside
    # this 0.5 uV excursion. The initial tangent alone misses 30% of dQ.
    for pins, polarity in (("g 0", 1), ("0 g", -1)):
        deck = f"""Vd d 0 .7
Vg {pins} pwl(0 {polarity*.16670025} 50p {polarity*.16670075})
M1 d g 0 0 core w=1u l=180n
.model core nmos (level=54 version=4.8.3 capmod=0 vth0=.45 u0=.05)
.tran to=50p maxstep=2p rtol=1e-5 atol=1e-9
.measure q i(Vg) integral
.end
"""
        got = solve(args, path, deck, "--stage-charge")
        compare(f"gate charge at {pins}", got, {"q": -polarity*1.892272061e-21}, {"q": 1e-26})


def continuation_bias(args, path):
    for name, (_, high, low) in continuation.CASES.items():
        deck = continuation.deck(name)
        ours = solve(args, path, deck)
        base = deck.partition(".op")[0]
        if name == "fin":
            # ngspice can fail at a singular intermediate CMG bias. Give
            # it nominal rails as a starting guess, released before OP.
            base = (base.replace("\nM", "\nN")
                    .replace("nmos (level=111", "bsimcmg_111 (type=1")
                    .replace("pmos (level=111", "bsimcmg_111 (type=-1"))
            guesses = " ".join(f"v(n{k})={.8*(k%2)}" for k in range(1, 33))
            base += f".nodeset v(vdd)=.8 {guesses}\n"
        probes = dict(high=f"v({high})", low=f"v({low})", supply="i(vdd)")
        log = ngspice(args, path, base + ".options reltol=1e-9 vntol=1e-10 abstol=1e-14",
                      "op\nprint " + " ".join(probes.values()))
        ref = {}
        for key, probe in probes.items():
            value, = [s.split(" = ")[1] for s in log.splitlines() if s.startswith(probe + " = ")]
            ref[key] = float(value)
        rail = 0.8 if name == "fin" else 1.2
        if not (abs(ours["high"]-rail) < 1e-6 and abs(ours["low"]) < 1e-6
                and ours["supply"] < 0):
            raise ValueError(f"{name} unexpected unloaded bias {ours}")
        if args.report:
            print(json.dumps(dict(circuit=name, bias=ours, ngspice=ref)))
        compare(name, ours, ref, dict(high=1e-9, low=1e-9, supply=2e-12))


def workers(args, path):
    # Interleaved families, private nodes and repeated cards in every lane.
    lines = ["Vd d 0 0.7", "Vg g 0 pulse(0.4 0.6 10p 20p 20p 80p 200p)",
             ".model bulk nmos (level=54 version=4.8.3 vth0=0.32 u0=0.05 rsh=10)",
             ".model fin nmos (level=111 rdsmod=1 rgatemod=1 rgext=5)"]
    for i in range(128):
        lines.extend([f"Mb{i} d g 0 0 bulk w=1u l=180n nrs=1 nrd=1",
                      f"Mf{i} d g 0 0 fin l=30n nfin={2+i%4}"])
    lines.extend([".tran to=50p maxstep=1p rtol=2e-3 atol=1e-5",
                  ".measure drain i(Vd) integral", ".measure gate i(Vg) min", ".end"])
    (path/"bank.cir").write_text("\n".join(lines)+"\n")
    cmd = [args.mirch, "--osdi", args.model, "--generic", "--batch", "--reuse"]
    script = "base bank.cir\nedit - Mb1.w=1.1u Mf1.nfin=7\nback -\n"
    masks = [None]
    if hasattr(os, "sched_getaffinity"):
        cpus = sorted(os.sched_getaffinity(0))
        masks = [cpus[:n] for n in sorted({1, min(2,len(cpus)), len(cpus)})]
    reference = None
    for mask in masks:
        def restrict():
            os.sched_setaffinity(0, mask)
        # Force the combined parallel path even when the bank has enough
        # repeated biases for the automatic policy to keep it serial.
        args_for_mask = cmd if mask and len(mask) == 1 else [*cmd, "--threads", "4"]
        result = subprocess.run(args_for_mask, cwd=path, input=script, text=True, capture_output=True,
                                timeout=30, preexec_fn=restrict if mask else None)
        if result.returncode:
            raise ValueError(f"mixed worker batch on {mask} failed {result.stdout[:500]} "
                             f"{result.stderr[:500]}")
        rows = list(map(json.loads,result.stdout.splitlines()))
        for row in rows:
            for key in ("seconds", "simulated_per_second"):
                del row["stats"][key]
        if (len(rows) != 3 or any(row["status"] != "ok" for row in rows)
                or rows[0]["results"] != rows[2]["results"]
                or rows[0]["results"] == rows[1]["results"]):
            raise ValueError(f"mixed worker edits or recovery failed on {mask} {rows}")
        if reference is not None and rows != reference:
            raise ValueError(f"mixed answers or solver decisions changed on {mask} "
                             f"{rows} vs {reference}")
        reference = rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("mirch","model","ngspice"):
        parser.add_argument(field,type=lambda p: Path(p).resolve())
    parser.add_argument("--report",action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path/"model.osdi").symlink_to(args.model)
        replicas.check(args.mirch, args.model, path)
        charge_kink(args, path)
        workers(args, path)
        continuation_bias(args, path)
        # Eight-device reduction of the coupled fabric. Gate kickback
        # and current into the bulk supply include nonlinear storage.
        observed = solve(args, path, (HERE/"reversal.cir").read_text())
        compare("mixed gate reversal", observed, dict(data=1.14661, charge=3.26904e-15),
                dict(data=2e-5, charge=1e-19))
        for temp in (27, -40, 25, 125):
            try:
                bias(args,path,temp)
                transient(args,path,temp)
            except (ValueError, KeyError, subprocess.SubprocessError) as error:
                raise ValueError(f".temp {temp} {error}") from error


def transient(args,path,temp):
    deck = f".temp {temp}\n" + WAVE
    elapsed = {}
    def measure(label, func, *params):
        start = time.perf_counter()
        result = func(args,path,*params)
        elapsed[label] = time.perf_counter()-start
        return result
    baseline = measure("mirch",solve,deck)
    fine = measure("fine",solve,deck,"tran.maxstep=0.5p","tran.rtol=5e-6","tran.atol=5e-9")
    # A tiny source charge can be the difference of fC terms. Check
    # the tight trajectory and an exact current perturbation at rest.
    tight = ("tran.maxstep=0.25p","tran.rtol=1e-6","tran.atol=1e-9")
    probe = deck.replace(".end", ".measure quiet i(Vbulk) at=50p\n.end")
    strict = measure("strict",solve,probe,*tight)
    quiet = strict.pop("quiet")
    if temp == 27:
        loaded = solve(args,path,"Ileak vdd 0 1f\n" + probe,*tight)
        delta = loaded["quiet"] - quiet
        if abs(delta + 1e-15) > 1e-19:
            raise ValueError(f"1 fA perturbation changed the bulk current by {delta:.17g} A")
    ref = references(args,path,temp,elapsed=elapsed)
    if args.report:
        print(json.dumps(dict(temp_c=temp,mirch=baseline,fine=fine,strict=strict,
                              **ref,wall_s=elapsed)))
    compare("Mirch refinement",baseline,fine,LIMITS,0.2)
    compare("Mirch tight refinement",fine,strict,LIMITS,0.2)
    for label in ("ngspice_fine", "ngspice_trap"):
        compare("transient vs " + label,baseline,ref[label],LIMITS)
        compare("tight transient vs " + label,strict,ref[label],LIMITS)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as e:
        sys.exit(f"Mixed model check failed. {e}")
