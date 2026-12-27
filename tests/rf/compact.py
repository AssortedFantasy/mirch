"""Check nonlinear terminal currents against ngspice transients at 1 GHz."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile


def circuit(model, mirror, ng):
    sign = -1 if mirror else 1
    kind = 'pmos' if mirror else 'nmos'
    base = 1 if mirror else 0
    offset = base+.8*sign
    tone = f'sin({offset} {.1*sign} 1G 0 0 114)' if ng else f'tone({offset} {.1*sign} 1G 24)'
    drive = f"""Vd d 0 {base+.7*sign}
Vg g 0 {tone}
Vs s 0 {base}
Vb b 0 {base}
"""
    if model == 'bsim4':
        return drive+f"""M1 d g s b t w=2u l=180n nrd=2 nrs=1
.model t {kind} (level=54 version=4.8.3 rgatemod=3 rbodymod=1 rsh=17 rshg=8 vth0={.44*sign} u0=.06)
"""
    if ng:
        return drive+f"""N1 d g s b t l=30n nfin=2
.model t bsimcmg_111 (type={sign} rdsmod=2)
"""
    return drive+f"""M1 d g s b t l=30n nfin=2
.model t {kind} (level=111 rdsmod=2)
"""


def execute(directory, command, deck):
    (directory/'input.cir').write_text(deck)
    p = subprocess.run(command+['input.cir'], cwd=directory, capture_output=True, text=True)
    if p.returncode:
        raise ValueError(f"{deck}\n{p.stderr[:500]} {p.stdout[:500]}")
    return p.stdout


def probes():
    for pin in 'dgsb':
        for k in range(4):
            for part in (['r', 'i'] if k else ['r']):
                yield f"{pin}{k}{part}", pin, k, part


def harmonic(directory, command, name, pmos, n):
    deck = circuit(name, pmos, False)+f".hb freq=1G harmonics={n} rtol=1e-7\n"
    for key, pin, k, part in probes():
        metric = 'real' if part == 'r' else 'imag'
        deck += f".measure {key} i(V{pin}) {metric} k={k}\n"
    row = json.loads(execute(directory, command, deck+'.end\n'))
    if row['status'] != 'ok':
        raise ValueError(row)
    return {key: y['value'] for key, y in row['results'].items()}


def transient(directory, exe, name, pmos, ps):
    deck = "* Compare nonlinear currents over the sixth cycle\n"+circuit(name, pmos, True)
    deck += ".option interp reltol=1e-7 abstol=1e-15 vntol=1e-10\n.control\n"
    if name == 'cmg':
        deck += "pre_osdi ./model.osdi\n"
    deck += f"set numdgt=17\ntran {ps}p 6n 5n {ps}p\nlet count = length(time)\nprint count\n"
    for key, pin, k, part in probes():
        factor = ("2*cos" if part == 'r' else "-2*sin")+f"(2*pi*{k}e9*time)" if k else "1"
        deck += f"let {key} = mean(i(v{pin})*{factor})\nprint {key}\n"
    log = execute(directory, [exe, '-n', '-b'], deck+'quit\n.endc\n.end\n')
    result = {k: float(v) for k, v in re.findall(r'(?m)^(count|[dgsb][0-3][ri]) = (\S+)', log)}
    if result.pop('count', None) != 1000/ps or result.keys() != {k for k, *_ in probes()}:
        raise ValueError(log[-500:])
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ngspice', required=True, type=Path)
    p.add_argument('--bsim4', type=Path, help='Mirch executable with BSIM4')
    p.add_argument('--cmg', type=Path, help='Mirch executable with OSDI')
    p.add_argument('--model', type=Path, help='BSIM-CMG 111.2.1 OSDI library')
    args = p.parse_args()
    if not (args.cmg or args.bsim4) or (args.cmg and not args.model):
        p.error('provide --bsim4 or both --cmg and --model')
    failed = False
    with tempfile.TemporaryDirectory() as d:
        directory = Path(d)
        if args.cmg:
            (directory/'model.osdi').symlink_to(args.model.resolve())
        for name, engine in [('bsim4', args.bsim4), ('cmg', args.cmg)]:
            if not engine:
                continue
            cmd = [engine.resolve()]
            if name == 'cmg':
                cmd.extend(['--osdi', './model.osdi'])
            for mirror in [False, True]:
                coarse, fine = [harmonic(directory, cmd, name, mirror, n) for n in (5, 9)]
                rough, target = [transient(directory, args.ngspice.resolve(), name, mirror, t)
                                 for t in (.5, .25)]
                limits = {k: 2e-12 + abs(v)*2e-5 for k, v in target.items()}
                error = {k: abs(v-target[k])/limits[k] for k, v in fine.items()}
                worst = max(error, key=error.get)
                reference_shift = max(abs(rough[k]-target[k])/limits[k] for k in fine)
                hb_shift = max(abs(coarse[k]-fine[k])/limits[k] for k in fine)
                passed = max(error[worst], reference_shift, hb_shift) < 1
                print(json.dumps(dict(model=name, pmos=mirror, worst=worst, score=error[worst],
                                      hb_shift=hb_shift, reference_shift=reference_shift,
                                      passed=passed, measured_A=fine, reference_A=target)))
                failed |= not passed
    if failed:
        raise SystemExit('Terminal-current difference or refinement exceeded the budget.')


if __name__ == '__main__':
    main()
