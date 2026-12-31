"""Clock a public SKY130 HD buffer and nine flops through the GCD extraction."""
from pathlib import Path
import argparse
import json
import math
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"python"))
from mirch.spef import read_spef

# Independent logical connectivity. A stale SPEF, changed cell type or
# missing endpoint should invalidate the stitched circuit during binding.
NET = "clknet_2_0__leaf_clk"
DRIVER = "clkbuf_2_0__f_clk"
RECEIVERS = [(444, 1), (434, 1), (430, 2), (416, 1), (432, 1), (414, 4),
             (418, 1), (429, 1), (445, 1)]


def deck(args, network, mode):
    lib = args.process.resolve()/"process.lib"
    hd = args.cache.resolve()/"hd/cells"
    text = [f'.lib "{lib}" {args.corner}', f'.include "{ROOT}/examples/mi/sky130/hd.inc"']
    for name in ("dfxtp_1", "dfxtp_2", "dfxtp_4", "clkbuf_4"):
        text.append(f'.include "{hd}/{name.split("_")[0]}/sky130_fd_sc_hd__{name}.spice"')
    text += ["Vdd vp 0 1.8", "Vclk clk 0 pulse(0 1.8 300p 50p 50p 750p 1.8n)",
             ".param launch=1.95n", "Vd data 0 pulse(0 1.8 {launch} 50p 50p 4n 10n)"]
    link = network.stitch()
    exposed = {p.name: network.nodes[p.name] for p in network.pins}
    loads, queries = [], []
    for i, (cell, strength) in enumerate(RECEIVERS):
        pin = f"_{cell}_:CLK"
        source = exposed[pin] if mode == "manual" else NET
        sense = link.nodes[pin] if mode == "stitched" else source
        text.append(f"X_{cell}_ {source} data 0 0 vp vp q{i} sky130_fd_sc_hd__dfxtp_{strength}")
        loads.append(f"Cq{i} q{i} 0 3f")
        queries += [f".measure t{i} v({sense}) rise=2 level=.9",
                    f".measure init{i} v(q{i}) at=1.78n", f".measure q{i} v(q{i}) at=2.95n"]
    driver = exposed[DRIVER+":X"] if mode == "manual" else NET
    text.append(f"X{DRIVER} clk 0 0 vp vp {driver} sky130_fd_sc_hd__clkbuf_4")
    text += [*loads, ".temp 25", ".tran to=3n maxstep=12p rtol=1e-4 atol=1u",
             f".measure drv v({driver}) rise=2 level=.9", *queries]
    if mode == "stitched":
        text.append(link.deck)
    elif mode == "manual":
        text.append(network.subckt()+network.instance(exposed))
    return "\n".join(text)+"\n.end\n"


def solve(args, body, launch, method):
    options = {"auto": [], "trap": ["tran.method=trap"],
               "fine": ["tran.rtol=2.5e-5", "tran.atol=2.5e-7"]}[method]
    cmd = [args.mirch, "run", "-", "--json", "--threads", "1", f"launch={launch}p", *options]
    start = time.perf_counter()
    p = subprocess.run(cmd, input=body, capture_output=True, text=True, timeout=240)
    elapsed = time.perf_counter()-start
    if p.returncode:
        raise RuntimeError(f"{cmd}\n{p.stderr}\n{p.stdout[:600]}")
    row = json.loads(p.stdout)
    data = {key: reading["value"] for key, reading in row["results"].items()}
    def bits(prefix):
        return "".join("0" if v < .18 else "1" if v > 1.62 else "?"
                       for i in range(len(RECEIVERS)) for v in (data[f"{prefix}{i}"],))
    if "1" in bits("init") or "?" in bits("init"):
        raise RuntimeError(f"first capture did not establish zero: {data}")
    return dict(bits=bits("q"), clock_ps=[data[f"t{i}"]*1e12 for i in range(len(RECEIVERS))],
                driver_ps=data["drv"]*1e12, q_V=[data[f"q{i}"] for i in range(len(RECEIVERS))],
                method=row["stats"]["method"], steps=row["stats"]["steps"], elapsed_s=elapsed)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("spef", type=Path)
    cli.add_argument("process", type=Path, help="verified SKY130 all-corners project")
    cli.add_argument("--cache", required=True, type=Path, help="verified SKY130 pr and hd source tree")
    cli.add_argument("--mirch", default="out/mirch")
    cli.add_argument("--corner", choices=("tt", "ss", "ff", "sf", "fs"), default="tt")
    cli.add_argument("--launch-ps", nargs="+", type=float, default=[2190., 2217.5, 2218.])
    cli.add_argument("--modes", nargs="+", choices=("ideal", "manual", "stitched"),
                     default=["ideal", "stitched"])
    cli.add_argument("--methods", nargs="+", choices=("auto", "trap", "fine"), default=["auto"])
    args = cli.parse_args()
    if not all(math.isfinite(t) and 1780 < t < 2900 for t in args.launch_ps):
        cli.error("launch the data ramp between 1780 and 2900 ps")
    subprocess.run([args.mirch, "pdk", "cells", args.process, "--cache", args.cache],
                   stdout=subprocess.DEVNULL, check=True)
    wire = read_spef(args.spef).extract(NET, boundary="ground")
    print(json.dumps(dict(net=NET, corner=args.corner, bit_order=[f"_{i}_" for i,_ in RECEIVERS],
                          extraction=wire.summary())), flush=True)
    for launch in args.launch_ps:
        for mode in args.modes:
            body = deck(args, wire, mode)
            for method in args.methods:
                row = solve(args, body, launch, method)
                print(json.dumps(dict(launch_ps=launch, mode=mode, replay=method, **row)), flush=True)


if __name__ == "__main__":
    main()
