# Will a 15-transistor comparator produce the right bit before the deadline?

This optional extension to the [connected SKY130 study](CONNECTED.md)
tests a reset StrongARM latch with finite input impedance, clock feedthrough,
shared supply impedance, buffered outputs and an extra 0.12 fF on one
internal discharge node. The 1.1 V common-mode voltage stays fixed.
The six suffixes give the differential input in µV. These nominal TT
transients omit mismatch, device noise and clock jitter. The offset is
a consequence of the chosen synthetic load imbalance.

## Protocol fixed before testing the candidate

An ngspice-only characterization placed the decision boundary between
3,124 and 3,126 µV. Keep both of these points, two flanking points at
3,120 and 3,130 µV and two controls at 3,000 and 3,250 µV. Count every
midpoint edge on both internal nodes and both buffered outputs.
Require the winning output to first reach 1.44 V by 2.050 ns and the
other output to stay below 0.36 V for an on-time decision. The 3,124 µV
case is expected to resolve late, with YN high. The other five are
expected to resolve on time. Compare the verdict, winning side and all
individual [measurement budgets](CONNECTED.md#what-the-checker-measures)
separately. A late circuit is a correct simulation when the reference
also resolves late and all measurements agree.

Use a fresh ngspice 47 KLU trap reference with 0.25, 0.1, 0.05 and 0.025 ps
caps and relative tolerances 2e-8, 5e-9, 1e-9 and 5e-10. Stop at the first
refinement consuming at most 10% of each budget. Run all six points at
the connected defaults, then compare settings in this table. Repeat three
times per timed pair. Keep numerical failures even when the bit is correct.

| Setting | Mirch cap ps | rtol | atol | ngspice cap ps | reltol |
|---|---:|---:|---:|---:|---:|
| Default | 25 | 0.01 | 0.0005 | 50 | 1e-5 |
| Loose | 50 | 0.02 | 0.001 | 100 | 1e-4 |
| Fine | 1 | 1e-5 | 1e-7 | 1 | 1e-7 |
| Finer | 0.1 | 1e-7 | 1e-9 | 0.1 | 5e-9 |

## Small replay

Use the [cached inputs](README.md) and set `NGSPICE` to ngspice 47 with KLU.
The first command uses a pair of controls found **after** the frozen runs.
The second cross-checks the reference using Gear with maximum order two.
The final comparison deliberately tests settings that failed.

```sh
work=$(mktemp -d)
python3 bench/pdk/connected.py "$cache" --mirch out/mirch-bsim4 --ngspice "$NGSPICE" \
    --cases sense3124 sense3126 --step 1 --rtol .0002 --atol 5e-6 \
    --ng-step .2 --ng-rtol 1e-7 --show --report "$work/pair.json"
python3 bench/pdk/check_gear.py "$cache" "$work/pair.json" --ngspice "$NGSPICE"
python3 bench/pdk/connected.py "$cache" --mirch out/mirch-bsim4 --ngspice "$NGSPICE" \
    --cases sense3124 sense3126 --step 50 --rtol .02 --atol .001 \
    --ng-step 100 --ng-rtol 1e-4 --reuse "$work/pair.json" --show \
    --emit "$work/loose" --report "$work/loose.json"
```

To inspect the two Mirch decks directly, run

```sh
out/mirch-bsim4 "$work/loose/sense3124-mirch.cir"
out/mirch-bsim4 "$work/loose/sense3126-mirch.cir"
```

Compare `valid`, `glitch`, `final_yp` and `final_yn`. The generated JSON
report gives the winner and signed headroom in `quantities` for each
reference and each completed candidate. Missing expected edges fail the
run. The ngspice error includes available final output voltages so a wrong
bit can be distinguished from an inconclusive missing crossing.

## Results on the frozen cases

The protocol frozen in `fe05eb2` (picked as `ffa05bb`) preceded the first
run of candidate `4803ff2`
(binary SHA-256 `9faba98809566cbb65db079886ac18d66c2cb27e87a6746ffda8a83d4735d380`).
The reference values below use trap. A separate check with Gear at 0.05 ps
and reltol 1e-9 agreed on the bit and deadline at all six points. The
largest differences were 0.060 ps and 12.4 µV. These are numerical checks
using shared models. They give no estimate of device variability.

| Differential µV | Winner | Reference valid ps | Quiet peak mV | Deadline margin ps | Mirch default valid ps | Mirch loose valid ps |
|---:|:---:|---:|---:|---:|---:|---:|
| 3,000 | YN | 1,512.981 | 122.855 | +537.019 | 1,511.481 | 1,507.249 |
| 3,120 | YN | 1,873.823 | 263.186 | +176.177 | 1,866.798 | 1,842.264 |
| 3,124 | YN | 2,086.190 | 317.239 | −36.190 | 2,053.326 | **1,968.847** |
| 3,126 | YP | 2,017.171 | 303.155 | +32.829 | 2,035.601 | **2,257.140** |
| 3,130 | YP | 1,860.322 | 260.236 | +189.678 | 1,863.108 | 1,880.251 |
| 3,250 | YP | 1,512.144 | 123.173 | +537.856 | 1,511.032 | 1,508.720 |

At loose controls Mirch gets **all six bits right and both close timing
decisions wrong**. At the connected defaults it gets both decisions right
but misses the per-probe measurement budgets on every circuit. The largest
absolute timing error reaches 33.87 ps. ngspice at the connected defaults
mislabels the 3,124 µV result as on time. At 3,126 µV it ends with YN at
1.8 V and YP at 84 nV, so the expected YP rising event is absent.

| Frozen settings | Mirch cases within all budgets | ngspice cases within all budgets |
|---|---:|---:|
| Default | 0 of 6 | 0 of 6 |
| Loose | 0 of 6 | 0 of 6 |
| Fine | 6 of 6 | 4 of 6 |
| Finer | 0 of 6 | 6 of 6 |

The fine Mirch run took 774–803 ms per circuit using three-run medians.
Worst absolute errors were 0.011 ps, 2.99 µV and 0.00029 fC. Finer
controls triggered `E_RESIDUAL` on all six at clock release. For example
at 3,120 µV near 350.005 ps the residual at `@Mpdp[dbody]` reached 0.576 pA
against a 0.500 pA limit. This is a failed solve. No bit should be inferred.

## Follow-up exploration

For all six points append `--repeat 3` and replace the case list with
`--cases sense3000 sense3120 sense3124 sense3126 sense3130 sense3250`.
Use fresh report paths. The four rows below are additional trials chosen
after the frozen experiment. The ranges span the six per-circuit medians.
Each pair ran in alternating order on a shared Linux host with affinity
to four physical cores. These are [full script times](CONNECTED.md#what-the-checker-measures)
including input generation, with separate untimed waveform audits.

| Mirch cap ps / rtol / atol | Passed | ms | ngspice cap ps / reltol | Passed | ms |
|---|---:|---:|---|---:|---:|
| 2 / .001 / 2e-5 | 6 | 151–156 | .5 / 5e-8 | 5 | 222–249 |
| 1 / .0002 / 5e-6 | 6 | 249–261 | .2 / 1e-7 | 6 | 437–461 |
| .5 / .002 / .0001 | 6 | 320–348 | .15 / 1e-5 | 6 | 552–581 |
| 1.5 / .001 / 2e-5 | 6 | 174–206 | .4 / 5e-8 | 5 | 270–274 |

The small replay uses the second row. Across all six cases, maximum
absolute errors were 0.1575 ps, 33.04 µV and 0.00461 fC for Mirch and
0.3238 ps, 67.53 µV and 0.00914 fC for ngspice. Both simulators stayed
under 28 MiB peak RSS in this row. At 3,124 µV Mirch took 261 ms
[260.5, 263.1] versus ngspice 437 ms [435.2, 437.8]. These measurements
compare two particular passing settings. Neither engine was exhaustively
tuned. Extrapolating to a different input or assigning a silicon timing
margin from these deterministic traces would require more evidence.

## Revisiting the clock release failure

After the frozen trial, `fac9084` bounded the influence of rounded charge
differences on transient step selection while keeping endpoint balance
checks. With the original six inputs and saved reference, the 0.1 ps cap,
`--rtol 1e-7 --atol 1e-9` replay now completed all six within budget. The
largest errors were 19.64 fs and 4.075 µV. The 3,124 µV decision was still
late and the 3,126 µV decision was on time. This was a single corrective
replay after discovery. The earlier failures remain in the frozen table.
