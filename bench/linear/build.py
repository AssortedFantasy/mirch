"""Build an isolated transient replay using an external SuiteSparse KLU."""
import argparse
from pathlib import Path
import shlex
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[2]
BUILD = ROOT/'out'/'replay'


def one(root, pattern):
    files = list(root.glob(pattern))
    if len(files) != 1:
        raise SystemExit(f"expected one {root}/{pattern}, found {len(files)}. Supply --include and --lib.")
    return files[0].parent.resolve()


def klu_flags(args):
    inc, lib = args.include, args.lib
    if args.store:
        inc = inc or one(args.store, '*-suitesparse-*-dev/include/klu.h')
        lib = lib or one(args.store, '*-suitesparse-*/lib/libklu.so')
    if not (inc or lib) and shutil.which('pkg-config'):
        for package in ('KLU', 'klu'):
            flags = subprocess.run(['pkg-config', '--cflags', '--libs', package],
                                   capture_output=True, text=True)
            if not flags.returncode:
                return shlex.split(flags.stdout)
    if not inc:
        # Older distributions install the headers without a .pc file.
        inc = next((p for p in map(Path, ('/usr/local/include/suitesparse', '/usr/include/suitesparse'))
                    if (p/'klu.h').is_file()), None)
    flags = ['-I'+str(inc.resolve())] if inc else []
    if lib:
        flags.extend(['-L'+str(lib.resolve()), '-Wl,-rpath,'+str(lib.resolve())])
    return [*flags, '-lklu']


def instrument(build_dir):
    # Instrument private copies at the exact call sites. Refuse source drift
    # rather than losing a stage or silently putting a timer into production.
    code = (ROOT/'src/transient.cpp').read_text()
    for before, after in [
        ('NodalLinear linear;', 'Recorder linear;'),
        ('excitation(t, end);', 'linear.begin(t,end); excitation(t, end);'),
        ('linear.solve(c,sys,alpha,first,stats,x,end);',
         'linear.mark(false,0); linear.solve(c,sys,alpha,first,stats,x,end);'),
        ('linear.resolve(last, stats);', 'linear.mark(true,0); linear.resolve(last, stats);'),
        ('++stats.newton;', 'linear.mark(second,k); ++stats.newton;'),
    ]:
        if code.count(before) != 1:
            raise SystemExit(f'transient.cpp capture anchor changed: {before}')
        code = code.replace(before, after)
    (build_dir/'instrumented.hpp').write_text(code)

    # Capture after assembly so compiled CSC, changes of coordinates and
    # repeated solves all emit the actual matrix supplied to the backend.
    code = (ROOT/'src/linear.cpp').read_text()
    marker = 'void finish(Vec& rhs, Stats& s, bool ready) {'
    if code.count(marker) != 1:
        raise SystemExit('linear.cpp finish anchor changed')
    replacement = marker + """
        if constexpr (std::is_same_v<Engine, Sparse>)
            return Recorder::capture(a, rhs, [&] { finish_impl(rhs, s, ready); });
        finish_impl(rhs, s, ready);
    }
    void finish_impl(Vec& rhs, Stats& s, bool ready) {"""
    (build_dir/'instrumented_linear.hpp').write_text(code.replace(marker, replacement))

    # Independently build an uninstrumented CLI to expose trajectory changes.
    marker = 'struct Linear::Data : GuardedSolver<Sparse> {};'
    if code.count(marker) != 1:
        raise SystemExit('linear.cpp backend anchor changed')
    replacement = 'namespace {\n#include "klu.hpp"\n}\nstruct Linear::Data : GuardedSolver<Klu> {};'
    solver = build_dir/'klu.cpp'
    solver.write_text('#include <klu.h>\n#include <chrono>\n' + code.replace(marker, replacement))
    return solver


def build():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--store', type=Path, help='explicit Xyce Nix store containing SuiteSparse')
    parser.add_argument('--include', type=Path, help='directory containing klu.h')
    parser.add_argument('--lib', type=Path, help='directory containing libklu.so')
    parser.add_argument('--compiler', default='g++')
    parser.add_argument('-j', '--jobs', type=int, default=4, help='parallel Make jobs (default 4)')
    parser.add_argument('--ngbuild', type=Path, help='configured ngspice tree for BSIM4')
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('expected one or more build jobs')
    build_dir = BUILD/'bsim4' if args.ngbuild else BUILD
    build_dir.mkdir(parents=True, exist_ok=True)
    solver = instrument(build_dir)
    klu = klu_flags(args)
    probe = '#include <klu.h>\nint main() { klu_common c; return !klu_defaults(&c); }\n'
    if subprocess.run([args.compiler, '-x', 'c++', '-', '-o', '/dev/null', *klu],
                      input=probe, text=True).returncode:
        raise SystemExit('Cannot build with SuiteSparse KLU. Install libsuitesparse-dev on Ubuntu '
                         'or supply --include and --lib. See bench/linear/README.md.')
    obj = 'out/bsim/' if args.ngbuild else 'out/'
    objects = [obj+p.stem+'.o' for p in sorted((ROOT/'src').glob('*.cpp'))
               if p.stem not in ('main', 'linear', 'transient')]
    make = ['make', '-s', f'-j{args.jobs}', 'CXX='+args.compiler]
    flags = [args.compiler, '-std=c++20', '-O3', '-g', '-Wall', '-Wextra', '-Isrc',
             '-Ibench/linear', '-iquote'+str(build_dir)]
    if args.ngbuild:
        objects.extend(['out/bsim4.a', '-lm'])
        make.extend(['NGBUILD='+str(args.ngbuild.resolve()), 'out/mirch-bsim4'])
        flags.extend(['-DMIRCH_BSIM4', '-pthread'])
    else:
        make.append('out/mirch-core')
    subprocess.run(make, cwd=ROOT, check=True)
    link = [*objects, '-ldl', *klu]
    subprocess.run([*flags, 'bench/linear/replay.cpp', *link, '-o', str(build_dir/'replay')],
                   cwd=ROOT, check=True)
    subprocess.run([*flags, str(solver), obj+'main.o', obj+'transient.o', *link,
                    '-o', str(build_dir/'mirch-klu')], cwd=ROOT, check=True)


if __name__ == '__main__':
    build()
