"""Time an ordered pair of native chain gradient requests and verify projections."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

from experiment import components, decks, directions, fresh, objectives, solve


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def worker(args):
    n, jobs = args.stages, args.worker
    flags = ['--centered',str(jobs)] if jobs else ['--feed','--widths']
    start = time.perf_counter_ns()
    with tempfile.TemporaryDirectory() as tmp:
        paths = list(decks(tmp,n,args.step))
        rows = [solve([args.adjoint,*flags,p])[0] for p in paths]
        sizes = rows[0]['parameters']
        if len(sizes) != 2*n or rows[1]['parameters'] != sizes:
            raise ValueError('Missing or inconsistent width list')
        objective = objectives(rows)
        derivatives = components(rows,sizes)
        data = dict(workers=jobs, seconds=(time.perf_counter_ns()-start)*1e-9,
                    objectives=objective, derivatives=derivatives, sizes=sizes,
                    records=[row['records'] for row in rows],
                    hashes=[sha(path) for path in paths],
                    peak_child_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    print(json.dumps(data,allow_nan=False))


def references(args, sizes, vectors, step, eps):
    edits = ['']
    for vector in vectors:
        for delta in (-eps,eps):
            edits.append(' '.join(f'{k}={sizes[k]*(1+delta*u):.17g}'
                                  for k,u in zip(sizes,vector)))
    with tempfile.TemporaryDirectory() as tmp:
        paths = list(decks(tmp,args.stages,step,True))
        if args.ref_workers == 1:
            rows = fresh(args.mirch,paths,edits)
        else:
            # Untimed validation runs can be independent processes. Each
            # request still solves both polarities with a fresh circuit.
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=args.ref_workers) as pool:
                rows = list(pool.map(lambda e: fresh(args.mirch,paths,[e])[0],edits))
    return [rows[0]] + [[(b-a)/(2*eps) for a,b in zip(rows[j],rows[j+1])]
                       for j in range(1,len(rows),2)]


def error(a, b):
    return abs(a-b)/(.0001+.01*abs(b))


def score(samples, ref):
    base = ref[0]
    return max((error(got/base[j],expected/base[j]),i,j)
               for i,(row,target) in enumerate(zip(samples,ref,strict=True))
               for j,(got,expected) in enumerate(zip(row,target,strict=True)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stages', type=int, default=40)
    parser.add_argument('--repeat', type=int, default=5)
    parser.add_argument('--step', type=float, default=2, help='maxstep in ps')
    parser.add_argument('--jobs', nargs='+', type=int, default=[1,8,16,32])
    parser.add_argument('--ref-workers',type=int,default=1,help='parallel untimed checks')
    parser.add_argument('--worker', type=int, help=argparse.SUPPRESS)
    parser.add_argument('--mirch', type=Path, default=Path('out/mirch'))
    parser.add_argument('--adjoint', type=Path, default=Path('out/sensitivity'))
    parser.add_argument('--report', type=Path, default=Path('out/gradients.json'))
    args = parser.parse_args()
    if args.stages < 2 or args.stages % 2 or args.repeat < 1 or min(args.jobs) < 1 or args.ref_workers < 1:
        parser.error('choose an even stage count and positive worker and repetition counts')
    if args.worker is not None:
        worker(args)
        return

    binary = [sha(args.mirch),sha(args.adjoint)]
    jobs = [0,*args.jobs]
    runs = []
    for trial in range(args.repeat):
        for j in jobs[::(-1)**trial]:
            start = time.perf_counter_ns()
            proc = subprocess.run([sys.executable,*sys.argv,'--worker',str(j)],
                                  text=True, capture_output=True, timeout=180)
            if proc.returncode:
                sys.exit(f'workers={j} failed: {proc.stderr[:800]}')
            data = json.loads(proc.stdout)
            data['wall_seconds'] = (time.perf_counter_ns()-start)*1e-9
            runs.append(data)
    sizes = runs[0]['sizes']
    vectors = list(directions(len(sizes)))
    # A coherent width perturbation keeps the delay signal measurable even
    # when random projections nearly cancel on a very long chain.
    vectors.append([1/math.sqrt(len(sizes))]*len(sizes))
    coarse = references(args,sizes,vectors,.5,.002)
    fine = references(args,sizes,vectors,.25,.001)
    refinement = score(coarse,fine)
    for r in runs:
        if r['sizes'] != sizes or r['hashes'] != runs[0]['hashes']:
            raise ValueError('Cases changed during the run')
        projected = [[math.fsum(u*g[j] for u,g in zip(v,r['derivatives']))
                      for j in range(2)] for v in vectors]
        r['worst'] = score([r['objectives'],*projected],fine)
        r['max_component_error'] = max(error(a/fine[0][j],b/fine[0][j])
            for x,y in zip(r['derivatives'],runs[0]['derivatives'],strict=True)
            for j,(a,b) in enumerate(zip(x,y)))
    if binary != [sha(args.mirch),sha(args.adjoint)]:
        sys.exit('A binary changed during the comparison.')
    args.report.write_text(json.dumps(dict(command=sys.argv,binary=binary,coarse=coarse,fine=fine,
                                           refinement=refinement,runs=runs),allow_nan=False)+'\n')
    if refinement[0] > .1:
        sys.exit(f'Inconclusive reference refinement {refinement}, replay {sys.argv}')
    worst = max((r['worst'],r['workers']) for r in runs)
    discrepancy = max(r['max_component_error'] for r in runs)
    if worst[0][0] > 1 or discrepancy > 1:
        sys.exit(f'Worst projection {worst}, component {discrepancy}, replay {sys.argv}')


if __name__ == '__main__':
    main()
