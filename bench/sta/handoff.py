"""Characterize two SKY130 cells, run OpenSTA and challenge the pin choice in SPICE."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

import timing

BENCH = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BENCH/'pdk'), str(BENCH)]
from cases import Case, deck
from check import digest, simulate
from connected import execute
from networks import Network
from refpaths import ngspice_executable
from sky130 import MANIFEST, PDK, cell_file, require


def characterize(pdk, args):
    def point(key):
        cell, pin, edge, slew, load = key
        c = Case(cell, pin, rising=edge == 'fall', ramp_ps=slew/.6, load_ff=load)
        source = deck(pdk, c, 'mirch', step=5)
        try:
            measured = simulate(pdk, c, 'mirch', args.mirch, source)['result']
        except ValueError as exc:
            raise ValueError(f'{key}: {exc}') from exc
        return key, {k: measured[k]*1e12 for k in ('delay', 'slew')}

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        points = dict(pool.map(point, timing.POINTS))
    caps = {}
    for cell, pins in timing.PINS.items():
        data = json.loads((pdk.root/cell_file(cell, '__tt_025C_1v80.lib.json')).read_text())
        caps[cell] = {p: data['pin,'+p]['capacitance']*1000 for p in pins}
    (args.output/'cells.lib').write_text(timing.liberty(points, caps))
    return points, caps


class RawLibrary:
    """Give Network.ngspice the original cell subcircuits and process wrappers."""
    def __init__(self, pdk):
        self.pdk = pdk

    def library(self, corner):
        inv = self.pdk.root/cell_file('inv')
        return self.pdk.raw('nand2', corner) + [f'.include "{inv}"']


def path(pdk, pin, launch, load, raw=False):
    net = Network(f'{pin}-{launch}', 4000)
    net.add('Vdd vp 0 1.8')
    for port, slew in timing.INPUTS.items():
        if port in launch:
            half = slew/1.2  # 20-80% to half the full ramp
            net.add(f'V{port} {port} 0 pwl(0 0 {1000-half}p 0 {1000+half}p 1.8 '
                    f'{2500-half}p 1.8 {2500+half}p 0)')
            net.pulse(port)
            for edge in timing.EDGES:
                for pct in (20, 80):
                    net.meter(f'{edge}_{port}_{pct}', f'v({port})',
                              f'{edge}=1 level={pct*net.supply/100}')
        else:
            net.add(f'V{port} {port} 0 1.8')
            net.pulse(port, initial_high=True, count=0)
    a, b = ('x', 'z') if pin == 'A' else ('z', 'x')
    if raw:
        net.add(f'XU1 {a} {b} 0 0 vp vp y1 sky130_fd_sc_hd__nand2_1',
                'XU2 y1 0 0 vp vp y sky130_fd_sc_hd__inv_1')
    else:
        net.cell(pdk, 'U1', a, 'y1', 'vp', b)
        net.cell(pdk, 'U2', 'y1', 'y', 'vp')
    net.add(f'Cwire y1 0 {timing.WIRE}f', f'Cload y 0 {load}f')
    net.pulse('y1', initial_high=True)
    net.pulse('y')
    for node in ('y1', 'y'):
        net.meter('mid_'+node, f'v({node})', 'at=1750p')
    return net


def check_path(pdk, args, pin, launch):
    native = path(pdk, pin, launch, args.load_ff)
    raw = path(pdk, pin, launch, args.load_ff, raw=True)
    delays = {edge: {} for edge in timing.EDGES}
    for name, net, source in [
        ('mirch', native, native.native(pdk, step=5, rtol=1e-4, atol=1e-6)),
        ('ngspice', raw, raw.ngspice(RawLibrary(pdk), step=2, rtol=1e-6, trace=True)),
        ('refined', raw, raw.ngspice(RawLibrary(pdk), step=1, rtol=1e-7, trace=True)),
    ]:
        ng = name != 'mirch'
        (args.output/f'{net.name}-{name}.cir').write_text(source)
        result = execute(net, source, args.ngspice if ng else args.mirch, ng, trace=True)
        values = result['values']
        require(abs(values['mid_y1']) < .001 and abs(values['mid_y']-1.8) < .001,
                f'{name} failed to settle between launches')
        for edge, start, nand_edge in [('rise', 1e-9, 'fall'), ('fall', 2.5e-9, 'rise')]:
            for port in launch:
                key = f'{edge}_{port}'
                slew = abs(values[key+'_80']-values[key+'_20'])*1e12
                require(abs(values[key]-start) < 1e-18, f'{name} wrong launch on {port}')
                require(abs(slew-timing.INPUTS[port]) < .001, f'{name} {key} slew {slew} ps')
            delays[edge][name] = (values[edge+'_y']-start)*1e12
            delays[edge]['nand_'+name] = (values[nand_edge+'_y1']-start)*1e12
    for edge, row in delays.items():
        for prefix in ('', 'nand_'):
            for engine in ('ngspice', 'mirch'):
                require(abs(row[prefix+engine]-row[prefix+'refined']) <= .05,
                        f'{edge} {prefix}{engine} off refined ngspice by over 0.05 ps: {row}')
    return delays


def run(args):
    pdk = PDK(args.cache)
    args.output.mkdir(parents=True)
    inputs = dict(mirch=args.mirch, ngspice=args.ngspice, sta=args.sta, manifest=MANIFEST)
    hashes = {name: digest(file.read_bytes()) for name, file in inputs.items()}
    points, caps = characterize(pdk, args)
    inputs['liberty'] = args.output/'cells.lib'
    hashes['liberty'] = digest(inputs['liberty'].read_bytes())
    results = {}
    for pin in 'AB':
        (args.output/f'{pin}.v').write_text(timing.verilog(pin))
        paths = results[pin] = {}
        for launch in ('x', 'z', 'xz'):
            try:
                sta = timing.analyze(args.sta, args.output, pin, launch, args.load_ff,
                                     args.limit_ps, points, caps)
                paths[launch] = check_path(pdk, args, pin, launch)
                for edge in timing.EDGES:
                    paths[launch][edge]['sta'] = sta[edge]
            except ValueError as exc:
                raise ValueError(f'U1.{pin} launch {launch}: {exc}') from exc

    # A missing, ambiguous or failed path above must prevent a complete verdict.
    for name, file in inputs.items():
        require(hashes[name] == digest(file.read_bytes()), f'{name} changed during run')
    worst = {pin: {engine: max(row[engine] for edges in paths.values() for row in edges.values())
                   for engine in ('sta', 'mirch', 'refined')} for pin, paths in results.items()}
    passing = {engine: [pin for pin in 'AB' if worst[pin][engine] <= args.limit_ps]
               for engine in worst['A']}
    report = dict(corner='tt', temperature_c=25, supply_v=1.8, threshold_pct=50, slew_pct=[20, 80],
                  load_ff=args.load_ff, wire_ff=timing.WIRE, limit_ps=args.limit_ps,
                  input_slew_ps=timing.INPUTS, pin_caps_ff=caps, grid_points=len(points),
                  arrival_ps=results, worst_ps=worst, passing=passing, sha256=hashes)
    (args.output/'report.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    if args.show:
        print('x pin   launch   edge    OpenSTA      Mirch   ngspice refined (ps)')
        for pin, paths in results.items():
            for launch, edges in paths.items():
                for edge, row in edges.items():
                    print(f"{pin:7} {launch:7} {edge:4} {row['sta']:10.5f} {row['mirch']:10.5f} "
                          f"{row['refined']:10.5f}")
        print(f'Meet {args.limit_ps:g} ps across all launches: {passing}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache', type=Path, help='verified bench/pdk SKY130 cache')
    parser.add_argument('output', type=Path, help='new local artifact directory')
    parser.add_argument('--mirch', type=Path, default=Path('out/mirch'))
    parser.add_argument('--ngspice', type=Path, help='ngspice 47 with KLU')
    parser.add_argument('--sta', default='sta', help='OpenSTA executable')
    parser.add_argument('--load-ff', type=float, default=11)
    parser.add_argument('--limit-ps', type=float, default=189)
    parser.add_argument('--jobs', type=int, default=2)
    parser.add_argument('--show', action='store_true')
    args = parser.parse_args()
    try:
        timing.weights(timing.LOADS, args.load_ff)
        require(math.isfinite(args.limit_ps) and args.limit_ps > 0, 'expected positive finite limit')
        require(args.jobs > 0, 'expected positive job count')
        sta = shutil.which(args.sta)
        require(sta, f'missing OpenSTA executable {args.sta}, supply --sta')
        args.sta = Path(sta).absolute()
        args.mirch = args.mirch.absolute()
        require(args.mirch.is_file(), f'missing {args.mirch}, supply --mirch with BSIM4')
        args.ngspice = ngspice_executable(parser, args.ngspice)
        run(args)
    except (ValueError, OSError, subprocess.TimeoutExpired) as exc:
        parser.error(str(exc))
