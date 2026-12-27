"""Replay individual closed-loop reference cycles as frozen PWL transistor decks."""

import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile


def deck(sim, row, offset, h):
    fall = 2000 * row["duty"]
    k = int(row["cycle"])
    if k in [2000, 3000]:
        a, b = (0, 1) if k == 2000 else (1, 0)
        load = f"""Ven en 0 PWL(0 {a} {offset-.0005:.17g}n {a} {offset+.0005:.17g}n {b} 2u {b})
Bload out 0 I={{V(out)*V(en)/2.4}}
"""
    else:
        load = "Rextra out 0 2.4\n" if 2000 < k < 3000 else ""
    common = f"""Synchronous buck, frozen control on cycle {k}
Vrail in 0 12
Vpm gp in PWL(0 0 2n -12 {fall:.17g}n -12 {fall+2:.17g}n 0 2u 0)
Vnm gn 0 PWL(0 0 {fall+22:.17g}n 0 {fall+24:.17g}n 12 1978n 12 1980n 0 2u 0)
Cgp gp in 100p ic=0
Cgn gn 0 100p ic=0
Mp sw gp in in hi l=1u w=1m
Mn sw gn 0 0 lo l=1u w=1m
.model hi pmos level=1 vto=-2 kp=4m lambda=0 gamma=0 is=1e-30
.model lo nmos level=1 vto=2 kp=4m lambda=0 gamma=0 is=1e-30
Dp sw in body
Dn 0 sw body
.model body d(is=1e-12 n=1)
Lsw sw w 10u ic={row["start_A"]:.17g}
Rw w out .02
Co out 0 22u ic={row["start_V"]:.17g}
Rout out 0 2.4
{load}"""
    if sim == "xyce":
        return common + f""".options device temp=27
.options timeint reltol=1e-6 abstol=1e-10 erroption=1
.tran {h}p 2u 0 {h}p uic
.print tran format=csv precision=17 v(out) i(Lsw) v(sw) i(Vrail)
.end
"""
    return common + f""".temp 27
.options reltol=1e-6 vntol=1e-8 abstol=1e-11 gmin=1e-14
.control
set wr_vecnames
set wr_singlescale
set numdgt=17
tran {h}p 2u 0 {h}p uic
wrdata wave v(out) i(Lsw) v(sw) i(Vrail)
quit
.endc
.end
"""


def score(path, row, offset=801):
    lo = hi = previous_v = row["start_V"]
    previous_i = row["start_A"]
    previous_p = previous_i * (300.15 * 1.380649e-23 / 1.602176634e-19
                               * math.log1p(previous_i / 1e-12))
    k = row["cycle"]
    def load(t, v):
        ramp = min(1., max(0., (t*1e9-offset)*1000+.5))
        extra = ramp if k == 2000 else 1-ramp if k == 3000 else int(2000 < k < 3000)
        return v*v*(1+extra)/2.4
    t0 = area = loss = rail_energy = demand = winding = previous_rail = 0.
    previous_load = load(0, previous_v)
    with path.open() as file:
        if next(file).lower().replace(",", " ").split() != [
                "time", "v(out)", "i(lsw)", "v(sw)", "i(vrail)"]:
            raise ValueError("unexpected vectors")
        for n, line in enumerate(file, 1):
            t, v, i, sw, rail = map(float, line.replace(",", " ").split())
            if not all(map(math.isfinite, (t, v, i, sw, rail))) or t < t0:
                raise ValueError("non-finite or unordered output")
            if t == 0:
                # Xyce reports uninitialized node voltages at t=0 under UIC.
                continue
            p = -12 * rail - i * sw
            loss += (p + previous_p) * .5 * (t - t0) * 1e6
            weight = .5*(t-t0)*1e6
            rail_energy -= 12*(previous_rail+rail)*weight
            load_power = load(t, v)
            demand += (load_power+previous_load)*weight
            winding += .02*(i*i+previous_i*previous_i)*weight
            previous_rail, previous_load, previous_i = rail, load_power, i
            area += (v + previous_v) * .5 * (t - t0)
            lo, hi = min(lo, v), max(hi, v)
            previous_p, previous_v, t0 = p, v, t
    if abs(t0 - 2e-6) > 1e-15:
        raise ValueError(f"truncated transient ends at {t0:.17g} s")
    return dict(samples=n, mean_V=area/2e-6, min_V=lo, max_V=hi, end_V=v, end_A=i,
                switch_uJ=loss, rail_uJ=rail_energy, load_uJ=demand, winding_uJ=winding)


def replay(sim, executable, row, offset, h, export):
    k = int(row["cycle"])
    net = deck(sim, row, offset, h)
    if export:
        export.mkdir(parents=True, exist_ok=True)
        (export / f"{sim}-{k}-{h}.cir").write_text(net)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "case.cir"
        path.write_text(net)
        ng = sim == "ngspice"
        result = subprocess.run([executable, *(["-b"] if ng else []), path.name],
                                cwd=tmp, text=True, capture_output=True, timeout=12)
        try:
            result.check_returncode()
            data = score(path.parent / ("wave" if ng else "case.cir.csv"), row, offset)
        except Exception as exc:
            raise RuntimeError(f"{sim} cycle {k} at {h} ps: {exc}\n"
                               f"{result.stdout[-600:]}\n{result.stderr[-600:]}") from exc
    dv = max(abs(row[key]-data[key]) for key in ("mean_V", "min_V", "max_V", "end_V"))
    di = abs(row["end_A"]-data["end_A"])
    ripple = abs((row["max_V"]-row["min_V"])-(data["max_V"]-data["min_V"]))
    ds = abs(data["switch_uJ"]/row["switch_uJ"]-1)
    result = dict(sim=sim, cycle=k, step_ps=h, output=data, reference=row,
                  delta_V=dv, delta_A=di, delta_ripple_V=ripple, rel_switch=ds)
    print(json.dumps(result), flush=True)
    return dv < 5e-5 and di < 2e-4 and ripple < 5e-5 and ds < .01


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("converter", type=Path)
    parser.add_argument("--ngspice", type=Path)
    parser.add_argument("--xyce", type=Path)
    parser.add_argument("--offset-ns", type=float, default=801)
    parser.add_argument("--step-ps", type=int, nargs="+", default=[40, 20])
    parser.add_argument("--export", type=Path)
    args = parser.parse_args()
    if not (args.ngspice or args.xyce):
        parser.error("supply --ngspice or --xyce executable path")
    if min(args.step_ps) < 1 or not .001 < args.offset_ns < 1999.999:
        parser.error("check resolution or load offset")
    with tempfile.TemporaryDirectory() as tmp:
        trace = Path(tmp) / "trace.csv"
        subprocess.run([args.converter.resolve(), "--method", "reference", "--steps", "512",
                        "--offset-ns", str(args.offset_ns), "--trace", trace],
                       check=True, stdout=subprocess.DEVNULL)
        with trace.open() as file:
            rows = [{key: float(val) for key, val in row.items()}
                    for row in csv.DictReader(file) if int(row["cycle"]) in
                    (0, 1999, 2000, 2001, 2999, 3000, 3001)]
    passed = True
    for sim, executable in (("ngspice", args.ngspice), ("xyce", args.xyce)):
        if executable:
            for h in args.step_ps:
                for row in rows:
                    good = replay(sim, executable.resolve(), row, args.offset_ns, h, args.export)
                    if h == min(args.step_ps):
                        passed &= good
    if not passed:
        raise SystemExit("finest external grid exceeds voltage, current or switch-loss limits")


if __name__ == "__main__":
    main()
