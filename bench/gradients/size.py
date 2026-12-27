"""One width edit chosen by the gradients, with independently refined verification."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile
import time

from experiment import chain, components, decks, fresh, objectives, solve


def edit(rows):
    # Linearized delay and energy on +/-10% widths. Start at the fastest
    # box corner, give back width changes in order of delay cost per joule.
    widths = rows[0]['parameters']
    delay, energy = objectives(rows)
    slopes = [(d/delay,e/energy) for d,e in components(rows,widths)]
    change = [.1 if d < 0 else -.1 for d,e in slopes]
    # Reserve 10% of the maximum first-order saving for model curvature.
    excess = sum(e*x+.01*abs(e) for (d,e),x in zip(slopes,change))
    candidates = [i for i,(d,e) in enumerate(slopes) if e*change[i] > 0]
    candidates.sort(key=lambda i: abs(slopes[i][0]/slopes[i][1]))
    for i in candidates:
        if excess <= 0:
            break
        e = slopes[i][1]
        saving = min(excess,2*e*change[i])
        change[i] -= saving/e
        excess -= saving
    if excess > 1e-12 or max(map(abs,change)) > .100001:
        raise ValueError('Infeasible linearized energy constraint or width bound')
    proposed = {k:v*(1+x) for (k,v),x in zip(widths.items(),change)}
    prediction = [sum(g[j]*x for g,x in zip(slopes,change)) for j in range(2)]
    return proposed, prediction


def ng_check(exe, tmp, widths, step):
    points = []
    for rise in (True,False):
        original = chain(40,rise,step).split('.tran')[0].splitlines()
        lines = ['40 stage edit', '.option klu method=gear maxord=2 reltol=1e-6 abstol=1e-15 vntol=1e-9 gmin=1e-20']
        for row in original:
            if row.startswith('.model'):
                row = row[:-1]+' is=1e-30)'
            elif row.startswith('M'):
                key = row.split()[0]+'.w'
                if key in widths:
                    row = re.sub(r'w=\S+', f'w={widths[key]:.17g}', row)
            lines.append(row)
        direction = 'rise' if rise else 'fall'
        lines.extend([f'.tran {step}p 10n 0 {step}p',
                      f'.measure tran delay when v(x40)=.9 {direction}=1',
                      '.measure tran charge integ i(Vdd) from=0 to=10n',
                      '.measure tran rail find v(x40) at=10n','.end'])
        path = tmp/'external.cir'
        path.write_text('\n'.join(lines)+'\n')
        proc = subprocess.run([exe,'-n','-b',path],text=True,capture_output=True,
                              cwd=tmp,timeout=60,check=True)
        data = dict(re.findall(r'^(delay|charge|rail)\s*=\s*(\S+)',proc.stdout,re.M))
        if ('Using KLU' not in proc.stdout or 'Error' in proc.stderr or
                abs(float(data['rail'])-(1.8 if rise else 0))>.001):
            raise ValueError('ngspice solver or final logic failure')
        points.append((float(data['delay'])-1.05e-9, -1.8*float(data['charge'])))
    return (sum(p[0] for p in points)/2,sum(p[1] for p in points))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mirch',type=Path,default=Path('out/mirch'))
    p.add_argument('--adjoint',type=Path,default=Path('out/sensitivity'))
    p.add_argument('--ngspice',type=Path)
    p.add_argument('--jobs',type=int,help='use centered differences instead of the adjoint')
    p.add_argument('--report',type=Path,default=Path('out/edit.json'))
    args = p.parse_args()
    start = time.perf_counter_ns()
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        flags = ['--centered',str(args.jobs)] if args.jobs else ['--feed','--widths']
        rows = [solve([args.adjoint,*flags,path])[0] for path in decks(tmp,40,1)]
        widths, prediction = edit(rows)
        overrides = ' '.join(f'{k}={v:.17g}' for k,v in widths.items())
        checks = {}
        for step in (.25,.125):
            paths = list(decks(tmp,40,step,True))
            checks[f'direct_{step}ps'] = fresh(args.mirch,paths,['',overrides])
        local = (time.perf_counter_ns()-start)*1e-9
        if args.ngspice:
            for step in (.25,.125):
                checks[f'ngspice_{step}ps'] = [ng_check(args.ngspice.resolve(),tmp,w,step)
                                              for w in ({},widths)]
        accepted = all(max(pair[1][j] for pair in checks.values()) <
                       min(pair[0][j] for pair in checks.values()) for j in (0,1))
        report = dict(widths=widths,predicted_fractional_changes=prediction,
                      seconds_including_direct_checks=local,checks=checks,accepted=accepted)
        args.report.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
        if not accepted:
            raise SystemExit(f'Width edit rejected at refined accuracy. See {args.report}')


if __name__ == '__main__':
    main()
