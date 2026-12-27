"""Generate native decks and independently perturb projected design directions."""
from pathlib import Path
import json
import math
import random
import subprocess


def chain(n, rise, step, verify=False):
    start, final = (0,1.8) if rise else (1.8,0)
    stop = max(10, math.ceil(3 + n*.04))
    lines = ['Vdd vdd 0 1.8', f'Vin x0 0 pwl(0 {start} 1n {start} 1.1n {final})',
             '.model n nmos (vto=.45 kp=200u lambda=.04)',
             '.model p pmos (vto=-.5 kp=100u lambda=.025)']
    for i in range(1,n+1):
        lines.extend([f'Mn{i} x{i} x{i-1} 0 0 n w=1u l=180n',
                      f'Mp{i} x{i} x{i-1} vdd vdd p w=1.7u l=180n',
                      f'C{i} x{i} 0 10f'])
    edge = 'rise' if rise != n%2 else 'fall'
    lines.extend([f'.tran to={stop}n rtol=.001 maxstep={step}p',
                  f'.measure t v(x{n}) {edge}=1 level=.9',
                  '.measure q i(Vdd) integral'])
    if verify:
        lines.append(f'.measure rail v(x{n}) at={stop}n')
    return '\n'.join(lines)+'\n.end\n'


def decks(tmp, n, step, verify=False):
    for rise in (True,False):
        path = Path(tmp) / f'{n}-{step}-{rise}.cir'
        path.write_text(chain(n,rise,step,verify))
        yield path


def solve(cmd, **kwargs):
    proc = subprocess.run(cmd, text=True, timeout=120, capture_output=True, **kwargs)
    if proc.returncode:
        raise RuntimeError(f'{cmd[:5]} exited {proc.returncode}: {proc.stderr[:500]}')
    return [json.loads(x) for x in proc.stdout.splitlines()]


def objectives(rows):
    a,b = [r['results'] for r in rows]
    return ((a['t']['value']+b['t']['value'])/2-1.05e-9,
            -1.8*(a['q']['value']+b['q']['value']))


def components(rows, params):
    a,b = rows
    out = []
    for k in params:
        scale = a['parameters'][k]
        dt, dq = [sum(r['results'][key]['derivatives'][k] for r in (a,b))*scale for key in ('t','q')]
        out.append((.5*dt, -1.8*dq))
    return out


def directions(count):
    rnd = random.Random(492)
    for _ in range(8):
        raw = [rnd.gauss(0,1) for _ in range(count)]
        norm = math.hypot(*raw)
        yield [v/norm for v in raw]


def fresh(mirch, paths, edits):
    lines = [f'c{i}-{j} {path} {edit}' for i,edit in enumerate(edits) for j,path in enumerate(paths)]
    rows = solve([mirch, '--feed', '--batch'], input='\n'.join(lines)+'\n')
    if len(rows) != len(lines):
        raise ValueError('truncated response')
    for j, row in enumerate(rows):
        if row['case'] != f'c{j//2}-{j%2}' or row['stats']['method'] != 'feed-rk4':
            raise ValueError(f'unexpected reference method or case {row}')
        rail = row['results']['rail']['value']
        # These tests use even stage counts, ascending input first.
        if abs(rail-(1.8 if j%2 == 0 else 0)) > 1e-3:
            raise ValueError(f'case {j} wrong final rail {rail}')
    return [objectives(rows[j:j+2]) for j in range(0,len(rows),2)]


def projection_check(rows, mirch, paths, eps, widths_only=True):
    sizes = rows[0]['parameters']
    params = [k for k in sizes if not widths_only or k.endswith('.w')]
    grads = components(rows,params)
    base = objectives(rows)
    vectors = list(directions(len(params)))
    edits = [' '.join(f'{k}={sizes[k]*(1+delta*u):.17g}' for k,u in zip(params,vec))
             for vec in vectors for delta in (-eps,eps)]
    runs = fresh(mirch,paths,edits)
    scores = []
    for i, vec in enumerate(vectors):
        for j in range(2):
            ref = (runs[2*i+1][j]-runs[2*i][j])/(2*eps*base[j])
            got = math.fsum(g[j]*u for g,u in zip(grads,vec))/base[j]
            scores.append((abs(got-ref)/(.0001+.01*abs(ref)),i,'energy' if j else 'delay',got,ref))
    return max(scores)
