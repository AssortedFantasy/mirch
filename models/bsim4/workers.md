# Parallel BSIM4 evaluation on connected circuits

The same [prepared plan](../../src/bsim_team.hpp) ran serially and with
worker selection enabled. All reported values, solve status, event status
and non-timing statistics matched exactly. These numbers isolate the
effect of parallel evaluation inside Mirch. The
[SKY130 tests](../../bench/pdk/README.md) address accuracy independently.

Four fresh processes per variant ran in alternating order on a 16-core
Linux x86-64 host with warm files. Each timed interval starts before
process launch and ends after JSON decoding. It includes netlist input,
elaboration and solving. Generating the decks, checking them against
ngspice and collecting traces are outside this timer. The solver revision
was `c425712` plus adaptive worker selection and the eight-lane threshold.
The table lists medians in milliseconds and one additional peak RSS
sample in KiB from GNU time.

| SKY130 deck | FETs | Serial wall | Worker wall (range) | Serial CPU | Worker CPU | Serial / worker peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| Eight inverters | 16 | 346 | 177 (150–179) | 345 | 700 | 7168 / 7168 |
| Register | 40 | 337 | 171 (170–173) | 337 | 674 | 7080 / 8192 |
| Clock network | 62 | 383 | 204 (186–207) | 383 | 795 | 7680 / 8448 |
| 8 × 4 array | 192 | 213 | 103 (93–106) | 213 | 369 | 8192 / 9472 |
| 16 × 12 array | 1152 | 1386 | 524 (511–530) | 1385 | 1999 | 16436 / 18868 |

Higher CPU consumption matters when running multiple simulations at
once. In a separate width sweep, 4, 8 and 12 lanes took 688, 607 and
556 ms on the larger array. They used 1767, 2313 and 2779 ms of CPU.
On the smaller array the same choices took 105, 112 and 99 ms wall,
with 376, 717 and 941 ms CPU. The automatic selection limits smaller
circuits to four lanes. A prototype that waited indefinitely for
workers even under contention took 34 s on one busy-host clock run,
against 4.9 s serially with that earlier solver. Adaptive retirement
limits repeated delays, though a slow first window remains possible.

## Replay

Use the [build instructions](README.md) and a populated public SKY130
cache. Set `NGSPICE` to the ngspice 47 executable. Save a default build
and rebuild with `-DMIRCH_BSIM_THREADS=1` for the serial control. The
commands use a new output directory and keep the default build in place.

```sh
dest=$(mktemp -d)
make -j4 bsim4 NGBUILD="$NGBUILD"
cp out/mirch-bsim4 "$dest/workers"
make -j4 bsim4 NGBUILD="$NGBUILD" \
  CXXFLAGS="-O3 -g -std=c++20 -Wall -Wextra -Wpedantic -DMIRCH_BSIM_THREADS=1"
cp out/mirch-bsim4 "$dest/serial"
make -j4 bsim4 NGBUILD="$NGBUILD"
run_worker_decks() {
  name=$1
  shift
  python3 bench/pdk/connected.py "$cache" --mirch "$dest/workers" \
    --ngspice "$NGSPICE" --report "$dest/$name.json" --emit "$dest/$name" "$@"
}
run_worker_decks large --cases array16x12 --step 50 --rtol .02 --atol .001
run_worker_decks small --cases array8x4 --step 100 --rtol .02 --atol .001
run_worker_decks logic --cases clock register --step 100 --rtol .002 --atol 2e-5
python3 bench/pdk/check.py "$cache" --suite chain --emit-only \
  --report "$dest/chain.jsonl" --emit "$dest/chain"
python3 models/bsim4/plan.py "$dest/serial" "$dest/workers" --repetitions 4 \
  --deck "$dest/large/array16x12-mirch.cir" \
  --deck "$dest/small/array8x4-mirch.cir" \
  --deck "$dest/logic/clock-mirch.cir" --deck "$dest/logic/register-mirch.cir" \
  --deck "$dest"/chain/0003*mirch.cir
```

## Predicting slowly moving MOS devices

The [BDF](../../docs/history/bdf.md#predicting-quiet-devices) and
[SDIRK2](../../docs/history/transient.md#predicting-quiet-compact-devices)
experiments extend the CMG 107 tangent to BSIM4, CMG 111 and PSP103VA.
They use it for one intermediate Newton correction. A physical stamp
must follow before the step can pass. A small voltage change cannot
guarantee a small error in an arbitrary compact model.

An independent check in [circuits.py](circuits.py) exercises a gate
excursion of 400 µV at 4 µV per maximum step. With gate leakage disabled,
the charge delivered by the gate source must return over the cycle. Check
that the drain current changes and returns, too. For a 0.8 V drain and
0.6 V starting gate, the rising ramp drew about 1.11118 aC. The signed
cycle integral was 0 C for BDF and 8.83 × 10⁻²⁴ C for SDIRK2. The
[plan test](plan_test.cpp) also checks that a stale, failed or predicted
stamp cannot supply the next tangent and that a small intrinsic channel
reversal forces a full evaluation.

On one allowed logical CPU, compare `47fcc29` with the first version of the
compact predictor. Each pair ran twice in AB, BA order with warm files.
Times cover reading a generated deck, launching a new process on stdin
and parsing JSON. Input generation and reference simulation are separate.
Both binaries used `--generic`, with `--profile` for SDIRK2. Peak child
RSS over the SKY130 runs was 13 MiB. The host was shared.

| Circuit | Method | Mean wall ms before → after | Mean CPU ms before → after | Newton iterations | Worst change in time / voltage / supply charge |
|---|---|---:|---:|---:|---:|
| SKY130 8 × 4 SRAM | BDF | 1423 → 1008 | 1419 → 1005 | 6697 → 6343 | 0.00063 fs / 0.53 nV / 0.00077 aC |
| SKY130 8 × 4 SRAM | SDIRK2 | 946 → 722 | 944 → 720 | 4916 → 4929 | 0.000067 fs / 1.47 nV / 0.00016 aC |
| SKY130 register | BDF | 790 → 707 | 784 → 702 | 16064 → 15863 | 0.030 fs / 0.65 nV / 0.419 aC |
| SKY130 register | SDIRK2 | 332 → 320 | 329 → 318 | 7521 → 7529 | 0.0091 fs / 0.025 nV / 0.00012 aC |
| CMG 111 chain, 32 stages | BDF | 184 → 129 | 183 → 128 | 1454 → 1454 | 0.000008 fs / 1.27 nV / 0.000006 aC |
| CMG 111 chain, 32 stages | SDIRK2 | 860 → 585 | 858 → 584 | 7266 → 7266 | 0.000001 fs / 0.077 nV / 0.000005 aC |

The largest differences from the finer ngspice 47 trace across the
four SKY130 runs were 7.82 fs, 3.41 µV and 7.87 aC. Both simulators
share BSIM4 equations. On the SRAM, the SDIRK2 profile recorded
292,916 predictions and 13 extra Newton iterations. The register saw
only 15,046 predictions. A second replay on another logical CPU matched
all six sets of results exactly but reversed the small SDIRK2 register
gain (304 → 317 ms mean wall). The SRAM and chain again took less time
with prediction. The benefit depends on activity and host contention.

A control with 16 rows and three columns of prebiased ASAP7 SRAM used
CMG 107, which already had prediction. Both builds took 772 BDF steps
and 1,612 Newton iterations and matched every measured value exactly.
Wall times ranged from 0.61 to 0.99 s under changing host load. Four
more pairs on a different logical CPU took 0.61–0.64 s in both builds.
A diagnostic counter found exact hits on only 2,259 of 274,873 adapter
requests. None of the 189,671 predictions had every voltage bit
unchanged. This gives little reason to expand the per-device cache.

### Replay the paired measurements

Use the [SKY130 cache](../../bench/pdk/README.md) and the existing
[CMG 111 build](../osdi/README.md). Set `before` and `after` to unified
release binaries at the revisions above, and `cpu` to one allowed
logical CPU. The fine references are in `cases[name].reference[-1].values`.

```sh
dest=$(mktemp -d)
python3 bench/pdk/connected.py "$cache" --mirch "$before" --ngspice "$NGSPICE" \
  --cases array8x4 register --step 100 --rtol .002 --atol 2e-5 --no-audit \
  --emit "$dest/decks" --report "$dest/report.json"
python3 -c 'from models.osdi.plan import chain; print(chain(32))' > "$dest/decks/cmg-mirch.cir"
for deck in "$dest"/decks/*-mirch.cir; do
  sed 's/^\.tran /.tran method=bdf /' "$deck" > "${deck%-mirch.cir}-bdf.cir"
done
taskset -c "$cpu" python3 - "$before" "$after" "$OSDI" "$dest/decks" <<'PY'
import json, pathlib, resource, subprocess, sys, time
before, after, model, decks = sys.argv[1:]
def cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime
for deck in sorted(pathlib.Path(decks).glob("*.cir")):
    if deck.name.endswith("-ngspice.cir"):
        continue
    opts = [] if "-bdf" in deck.name else ["--profile"]
    if deck.name.startswith("cmg-"):
        opts.extend(["--osdi", model])
    for index, exe in enumerate((before, after, after, before)):
        start, used = time.perf_counter(), cpu()
        row = json.loads(subprocess.check_output([exe, "--generic", *opts, "-"],
                                                 input=deck.read_bytes()))
        print(deck.name, exe, time.perf_counter()-start, cpu()-used, row["stats"]["newton"])
        assert row["status"] == "ok"
        deck.with_suffix(f".{index}.json").write_text(json.dumps(row))
PY
```

## Directional prediction

A changing supply can move every transistor in an idle cell. The
[directional predictor](../../docs/history/transient.md#predicting-quiet-compact-devices)
uses two physical points to predict the next Newton correction.
The full device laws still decide acceptance. The extra per-task
history uses three arrays of 11 doubles for BSIM4 or 14 for OSDI,
plus two flags.

Starting from `0d0c0a0` with the solver changes of `92b92b5` on both
sides, compare tangent-only and directional BDF on one logical CPU.
Two fresh CLI pairs ran in AB, BA order on shared x86-64 Linux.
Mean wall time includes reading or generating each deck, launch on
stdin, simulation and JSON decoding. CPU time tracked wall within
0.01 s on each mean. Sibling load changed during the run. Peak
child RSS across the adders was 16 MiB. A plan evaluation covers
all devices. A prediction skips one device request and might
replace an exact cache hit.

| Adder | Plan evaluations | Predicted stamps | Mean wall s | Largest carry change fs |
|---|---:|---:|---:|---:|
| ASAP7 8-bit standard | 5418 → 5423 | 286738 → 380508 | 2.60 → 2.32 | 0.000015 |
| ASAP7 16-bit standard | 10465 → 10470 | 1390498 → 1830200 | 14.96 → 13.56 | 0.00012 |
| ASAP7 8-bit tight | 7645 → 7650 | 357572 → 486744 | 6.09 → 5.72 | 0.000003 |
| FreePDK45 8-bit mode 000 | 9314 → 9430 | 552708 → 711910 | 2.71 → 2.21 | 0.00015 |
| FreePDK45 8-bit mode 311 | 41227 → 37260 | 2892102 → 3267901 | 12.43 → 11.02 | 0.000015 |

The FreePDK45 adder adds complementary operands and a rising carry.
Both modes gave all ones before the edge and all zeros plus carry
afterwards. Carry times differed from ngspice 47 by less than 1 fs.
The equations are shared. This checks integration and event timing,
not fabrication accuracy.

The [ASAP7 bank](../../bench/asap7/BANK.md) retained every expected
state and flipped the single weakened cell. Across three AB, BA pairs
its median wall time fell from 1.29 to 1.27 s but its mean rose from
1.37 to 1.46 s. A [bank of 1,024 parallel devices](plan.py) stayed
at 49,152 predictions and rose from 19.0 to 20.4 ms. On that script's
mixed-revision inverter chain the largest shifts were 0.117 fs,
2.65 µV and 0.197 aC. There is no general speed or error guarantee.

For the bulk trial use the same `cards` and `adder` functions as the
following command and add `--generic --profile` to the simulator
invocation for counts. The reference runs were separate from timing.

```sh
export MIRCH_THREADS=1
python3 models/bsim4/networks.py out/mirch out/process/free45/process.lib \
  --method bdf --mode 000 311 --ngspice out/references/bin/ngspice-47 --report
python3 tests/linear/ripple.py --bits 8 16 --case timing --control std \
  --method bdf --process out/process/asap7-corners --mirch out/mirch
python3 bench/asap7/bank.py --columns 8 --mode full --profile --json
```
