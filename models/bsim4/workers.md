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
make -W src/bsim.cpp -j4 bsim4 NGBUILD="$NGBUILD" \
  CXXFLAGS="-O3 -g -std=c++20 -Wall -Wextra -Wpedantic -DMIRCH_BSIM_THREADS=1"
cp out/mirch-bsim4 "$dest/serial"
make -W src/bsim.cpp -j4 bsim4 NGBUILD="$NGBUILD"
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
