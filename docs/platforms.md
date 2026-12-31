# Replaying a circuit on different CPUs

Can a move from a workstation to an Arm server change a design decision?
At `66c6aa3`, all five Linux builds agreed on the 19 decks in the
[design suite](../bench/unfamiliar/README.md), including one absent
crossing. Across 91 numerical measurements, the largest spreads by unit
were 2.80 µV, 0.123 fs, 1.36 zC and zero degrees, rounded up. The largest
voltage spread was the **minimum** supply voltage under a damped PRBS load.
Repeat with a finer grid before acting on a margin that small.

## What runs where

| Platform | Build | Checks |
|---|---|---|
| Linux x86-64 | [Core and optional models](models.md) | Offline CI on pushes and PRs. The larger checks below run separately. |
| Linux AArch64 | [BSIM4 and native OSDI modules](models.md#linux-arm64) | Same core CI. Tests exercise NEON kernels and [compensated residuals](../tests/linear/README.md#end-to-end-measurements-on-arm). |
| Apple Silicon | [GNU Make and GCC 15](../tools/testing.md#apple-silicon) | Experimental. Selected core suites, [native C and Python clients](../lib/README.md) and a separate [BSIM4 relocation check](models.md#apple-silicon) on main. OSDI requires Linux. |

The five Linux builds used Neoverse N1 and V2, Xeon Platinum 8581C,
EPYC 7B13 and EPYC 9B45. All used GCC 13.3 except the 9B45 with GCC 14.2.
Use native modules for each architecture. Compare the model source
revision and options before comparing results. The binaries will differ.

## Reproduce the comparison

Prepare a [mixed solver](models.md) and a compatible CMG 111.2.1 module.
Use one JSON output per build. Keep the decks and analysis settings fixed.

```sh
python3 bench/unfamiliar/run_suite.py --mirch out/mirch --osdi "$OSDI" \
    --out run.json --jobs 4
# After collecting each run under a distinct filename
python3 bench/unfamiliar/compare_runs.py arm.json intel.json amd.json
```

The checker compares input digests, units, result sets, missing events
and predicted decisions. It reports absolute spreads by unit. Choose a
margin for the measurement you care about. Use one job for timings.

Repeating the comparison at `d5cfe38` preserved all 19 decisions and the
absent crossing. The largest spreads across the five builds were 2.80 µV,
0.036 fs, 3.22 zC and zero degrees, rounded up. The damped supply still
had the largest voltage spread. The largest timing and charge differences
both came from the coupled RC fabric.

| Additional check | What to look for |
|---|---|
| [ASAP7 logic and supply connections](../examples/asap7/README.md#check-logic-and-global-supplies-across-corners) with `--exhaustive` on the logic driver | At `66c6aa3`, all 190,272 vectors passed on each CPU. Worst rail error was 0.359 mV. Of 96 transient comparisons the extracted SRAM-flavor flop at SS missed **both** requested crossings with either rail connection. |
| [Reference translation](../bench/pdk/README.md#does-the-ground-reference-change-the-answer) | At `655c040`, 5,040 trials per CPU covered 14 public kits, 30 corners and three temperatures. A 1,440-case BDF run moved isolated circuits as far as +800 V. Check rail differences and net current or charge at the sole reference. |
| [32-bit multiplier](../bench/pdk/MULTIPLIER.md) | Check all 64 output voltages against integer arithmetic. Nine cold starts per CPU test bias convergence, leaving switching behavior open. |
| [Carry and charge](../tests/linear/README.md) | At `655c040`, with `--control very --case timing`, the 8-bit and 16-bit delays rounded to 138.510 ps and 282.509 ps on all five CPUs. Accepted steps varied from 3,396 to 3,398 and 6,427 to 6,429. |

These runs exercise different compilers, evaluation paths and rounding.
All five still share solver code and compact equations. Compare against
[physical predictions and independent controls](evidence.md) before
drawing conclusions about a circuit. Keep the revision with the results.
In particular, the mixed charge gradient check at `655c040` exposed
cancellation in the finite difference. [Refining the two forward
trajectories](../tests/gradients/shared.md) resolved it.

## Check the interfaces together

At `7dac62e`, all five Linux builds passed 18 groups of checks, including
the core and mixed-model suites, native clients, 119 capability probes,
[behavioral rates](../tests/behavior/README.md), coupled transmission
lines and periodic noise. To repeat a subset with a mixed build, run

```sh
make -sj4 check-shared NATIVE=models
python3 tests/python/mixed_diff.py out/mirch-models "$OSDI" --library out/libmirch.so
python3 tests/behavior/rates.py out/mirch --show
python3 bench/line/coupled.py --split --mirch out/mirch
python3 bench/pss/compact_noise.py --mirch out/mirch-models --osdi "$OSDI" --ring --show
```

The last command checks stationary spectra before running a BSIM4 ring
oscillator. With 16 sideband pairs all five builds gave 2.4826544 GHz
and −77.57783 dBc/Hz at 1 MHz offset. This tests reproducibility of the
explicit frozen-bias noise approximation. Refining the sideband count
cannot establish how well that approximation represents a switching device.

## Windows x64

Download the ``mirch-windows-x64`` artifact from a successful
[Windows packages run](https://github.com/AssortedFantasy/mirch/actions/workflows/windows.yml)
while signed in to GitHub. These previews carry the checkout's version.
The published 0.3.0 wheels predate Windows support.

Extract the artifact. It contains a wheel and a standalone ZIP. To use the
wheel, open PowerShell in that directory with 64-bit Python 3.10+ and run

```powershell
py -m venv .venv
$wheel = (Get-ChildItem .\mirch-*-win_amd64.whl).FullName
.\.venv\Scripts\python.exe -m pip install $wheel
.\.venv\Scripts\mirch.exe --version
```

For the standalone program, extract the inner ZIP too. Keep the folders
together. From its root run ``.\bin\mirch.exe run examples\mirror.cir``.
Expect −95.856 µA at the drain. The solver, BSIM4 and binary traces work
without Python. Helper commands such as ``spef`` and ``pdk`` use Python on PATH
or an absolute ``MIRCH_PYTHON`` path. The wheel supplies its own launcher.

The x64 executable and DLL use Windows system libraries. They are unsigned.
Both load explicitly supplied Windows x64 OSDI 0.5 modules. Use a trusted
Windows build of the device, including its dependencies. A Linux module
has the same file extension but a different binary format. For example,
from a source checkout with [a compiled BSIM-CMG 111 module](../packaging/maintainers.md#windows-x64)
and the wheel active, run

```powershell
mirch run models\mixed\buffer.cir --osdi .\bsimcmg.osdi --record --json
```

The output rise is about 220.88 ps. The record includes the module hash.
Python's `NativeSession` accepts the same explicit path through `osdi=`.
