"""Generate and run a 5,000-period sampled feedback experiment inside ngspice."""

import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
import time

from check import FROZEN_NS, errors
from replay import deck


def vector(name, points):
    data = [x for pair in points for x in pair]
    return "\n".join([f"let {name}=vector({len(data)})"] +
                     [f"let {name}[{j}]={x:.17g}" for j, x in enumerate(data)])


def circuit(n, step_ns, offset):
    # Use the frozen replay's model cards, with the actual IC on cycle zero.
    first = dict(cycle=0, duty=.4, start_A=1.711895419, start_V=4.799107002)
    common = deck("ngspice", first, offset, 20).split(".control")[0].split("\n", 1)[1]
    # Redundant collinear PWL knots force time resolution on the gate ramps.
    # The n-channel's last ramp starts at 1978 ns regardless of duty.
    knots = [
        vector("pbase", [(2e-9*j/n, -12*j/n) for j in range(n+1)] +
               [(2e-9*j/n, -12+12*j/n) for j in range(n+1)] + [(2e-6, 0)]),
        vector("pshift", [(0, 0)]*(n+1) + [(1, 0)]*(n+1) + [(0, 0)]),
        vector("nbase", [(0, 0)] + [(22e-9+2e-9*j/n, 12*j/n) for j in range(n+1)] +
               [(1978e-9+2e-9*j/n, 12-12*j/n) for j in range(n+1)] + [(2e-6, 0)]),
        vector("nshift", [(0, 0)] + [(1, 0)]*(n+1) + [(0, 0)]*(n+2)),
    ]
    for k, (a, b) in enumerate([(0, 1), (1, 1), (1, 0), (0, 0)]):
        knots.append(vector(f"ld{k}", [(0, a), ((offset-.0005)*1e-9, a),
                                       ((offset+.0005)*1e-9, b), (2e-6, b)]))
    return f"""Synchronous buck sampled feedback
{common}Ven en 0 PWL(0 0 {offset-.0005:.17g}n 0 {offset+.0005:.17g}n 0 2u 0)
Bload out 0 I={{V(out)*V(en)/2.4}}
.control
set noaskquit
set numdgt=17
let duty=.4
let k=0
let ia=1.711895419
let vo=4.799107002
{chr(10).join(knots)}
repeat 5000
  let f=duty*2e-6
  let ph=pbase+pshift*f
  let nl=nbase+nshift*f
  alter @vpm[pwl] = ph
  alter @vnm[pwl] = nl
  alter @lsw[ic] = ia
  alter @co[ic] = vo
  if k eq 2000
    alter @ven[pwl] = ld0
  end
  if k eq 2001
    alter @ven[pwl] = ld1
  end
  if k eq 3000
    alter @ven[pwl] = ld2
  end
  if k eq 3001
    alter @ven[pwl] = ld3
  end
  tran {step_ns}n 2u 0 {step_ns}n uic
  let n=length(time)-1
  let tstop=time[n]
  let pin=-12*i(Vrail)
  let p=pin-v(sw)*i(lsw)
  let load=v(out)^2*(1+v(en))/2.4
  let wire=.02*i(lsw)^2
  let energy=integ(p)
  let inarea=integ(pin)
  let outarea=integ(load)
  let warea=integ(wire)
  let loss=(p[0]*time[0]+energy[n])*1e6
  let input=(pin[0]*time[0]+inarea[n])*1e6
  let demand=(load[0]*time[0]+outarea[n])*1e6
  let winding=(wire[0]*time[0]+warea[n])*1e6
  let area=integ(v(out))
  let avg=(vo*time[0]+area[n])/2e-6
  let lo=vecmin(v(out))
  let hi=vecmax(v(out))
  let start_i=@lsw[ic]
  let start_v=@co[ic]
  let end_i=i(lsw)[n]
  let end_v=v(out)[n]
  print k tstop duty ia vo start_i start_v end_i end_v avg lo hi loss input demand winding
  let const.ia=end_i
  let const.vo=end_v
  let const.duty=duty+.0002*(4.8-avg)
  if duty lt .1
    let const.duty=.1
  end
  if duty gt .8
    let const.duty=.8
  end
  let const.k=k+1
  destroy $curplot
end
quit
.endc
.end
"""


def read_output(text):
    rows = []
    for match in re.finditer(r"^(?:const|tran\d+)\.(\w+) = (\S+)", text, re.MULTILINE):
        key, value = match.groups()
        if key == "k":
            rows.append({})
        row = rows[-1]
        row[key] = float(value)
        if not math.isfinite(row[key]):
            raise ValueError(f"nonfinite {key} in cycle {len(rows)-1}")
    if len(rows) != 5000:
        raise ValueError(f"expected 5000 periods, got {len(rows)}")
    for k, x in enumerate(rows):
        if x["k"] != k or abs(x["tstop"]-2e-6) > 1e-15:
            raise ValueError(f"bad stop time or missing cycle {k}")
        if x["ia"] != x["start_i"] or x["vo"] != x["start_v"]:
            raise ValueError(f"modified ICs differ at cycle {k}")
        if k and (rows[k-1]["end_i"] != x["ia"] or rows[k-1]["end_v"] != x["vo"]):
            raise ValueError(f"state continuity failure at cycle {k}")
        duty = .4 if k == 0 else min(.8, max(.1, rows[k-1]["duty"]+.0002*(4.8-rows[k-1]["avg"])))
        if abs(x["duty"]-duty) > 1e-13:
            raise ValueError(f"feedback failure at cycle {k}")
        x["lo"] = min(x["lo"], x["vo"])
        x["hi"] = max(x["hi"], x["vo"])
    return rows


def summarize(rows, offset):
    def window(a, b):
        gap = 0
        first = None
        data = rows[a:b]
        for k, x in enumerate(data, a):
            gap = gap + 1 if abs(x["avg"]-4.8) <= .048 else 0
            if gap == 20 and first is None:
                first = k-19
        return dict(min_V=min(x["lo"] for x in data), max_V=max(x["hi"] for x in data),
                    ripple_V=max(x["hi"]-x["lo"] for x in data), recovery_cycle=first)

    result = window(0, 5000)
    del result["recovery_cycle"]
    x = rows[-1]
    rail, winding, switch, load = [math.fsum(r[key] for r in rows)
                                  for key in ("input", "winding", "loss", "demand")]
    delta = 5*(x["end_i"]**2-rows[0]["ia"]**2)+11*(x["end_v"]**2-rows[0]["vo"]**2)
    result.update(cycles=5000, offset_ns=offset, final_A=x["end_i"], final_V=x["end_v"],
                  spans=[window(0, 2000), window(2001, 3000), window(3001, 5000)],
                  switch_uJ=switch, rail_uJ=rail, winding_uJ=winding, load_uJ=load,
                  storage_change_uJ=delta, imbalance_uJ=rail-switch-load-winding-delta,
                  gate_uJ=.00288*len(rows))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ngspice", type=Path)
    parser.add_argument("report", type=Path, help="check.py --full --report file")
    parser.add_argument("--knots", type=int, default=20, help="intervals per 2 ns gate ramp")
    parser.add_argument("--hold-ns", type=int, default=5, help="maximum step in ns")
    parser.add_argument("--frozen", action="store_true")
    parser.add_argument("--export", type=Path, help="write the exact ngspice script")
    args = parser.parse_args()
    if args.knots < 1 or args.hold_ns < 1:
        parser.error("expected positive knot and step controls")
    reference = json.loads(args.report.read_text())["reference"]["runs"][int(args.frozen)]["ref1024"]
    offset = FROZEN_NS if args.frozen else 801
    start = time.perf_counter_ns()
    net = circuit(args.knots, args.hold_ns, offset)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "feedback.cir"
        path.write_text(net)
        result = subprocess.run(["/usr/bin/time", "-f", "rss_KiB %M",
                                 args.ngspice.resolve(), "-b", path.name], cwd=tmp,
                                capture_output=True, text=True, timeout=240)
        if result.returncode or re.search(r"error|aborted|warning|trouble", result.stderr, re.I):
            raise ValueError(f"ngspice error\n{result.stderr[:1000]}")
        rows = read_output(result.stdout)
        measurements = summarize(rows, offset)
    elapsed = time.perf_counter_ns()-start
    if args.export:
        args.export.write_text(net)
    diff = errors(measurements, reference)
    rss = int(re.search(r"rss_KiB (\d+)", result.stderr).group(1))
    print(json.dumps(dict(ngspice=measurements, maxrss_KiB=rss, elapsed_ns=elapsed,
                          knots=args.knots, step_ns=args.hold_ns, error=diff)))
    if diff["score"] > 1:
        raise SystemExit("above budget")


if __name__ == "__main__":
    main()
