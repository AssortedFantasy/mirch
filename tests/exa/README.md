# Exa circuit replays

The 42 inputs came from the external Exa gauntlet against v0.1.0
(`fb42859`). Filenames describe the original reports. The runner uses
one public set of test circuits, with no private decks or model binaries.
Build [BSIM4 and OSDI](../../docs/models.md) first. The five CMG 107
cases also use the [ASAP7 all-corners kit](../../docs/pdk.md).

```sh
python3 tests/exa/replay.py out/mirch-models --jobs 4
python3 tests/exa/replay.py out/mirch-models --asap7 out/process/asap7-corners --jobs 4
python3 tests/exa/replay.py out/mirch-models --case 18 --case 34
```

Use `--timeout` to change the per-command hang guard. Times include the
control runs. Keep the campaign off the default test path.
The [Yotta replays](../yotta/README.md) cover the next set of converters,
oscillators, harmonic balance, DC feedback and passive channels.

## What the checks mean

On Linux x86-64, 35 cases returned complete results. One transfer function
(39) solves with gain −1.66911 and output resistance 914.87 Ω. Its open
gate has zero input conductance, so the resistance is unavailable and
the CLI returns 1. Six reports remain unresolved. The replay checks
that they fail explicitly and exercises separate controls. If a future
solver resolves one, replace its diagnostic check with electrical evidence.

- **03–07, 19, 28, 31, 33–35, 41** cover bias, voltage coordinates,
  commutation, winding constraints and integration. Case 04's sole ground
  return carries zero current. Case 34's output at 195 µs is 45.19 V,
  still well below the 70.63 V periodic mean. The check runs both SDIRK2
  and shooting. Case 35 tests explicit trap. Explicit SDIRK2 still runs
  into the step budget, as does trap if coupling rises from 0.95 to 0.97.
  With `tran.maxsteps=6000000`, SDIRK2 took 3,677,820 and 4,330,542
  steps respectively. At 95 µs its 6.848296 V and 5.855584 V outputs
  differ by under 6 µV from BDF with `tran.rtol=1e-7 tran.atol=1e-10`.
  Default trap differs by 159 µV at 0.95. Refining trap tenfold cut the
  difference to 35 µV and used just over two million steps.
  A second pass on 28 checks the signed area across the 10 µH leakage
  inductance over eight switching periods. Sampled quadrature at
  `2f7c32f` gave +394 pV·s on auto and −1,317 pV·s on trap. The current
  change gives +29.50 pV·s on both. The [winding tests](../magnetics/check.py)
  also check an analytic ramp, its derivatives and signed mutual terms.
- **08–10, 29–30, 36, 38** check [shooting](../../docs/shooting.md).
  In 08 the original driven command starts before a nonperiodic kick
  finishes. Keep that refusal and locate the autonomous orbit after
  startup instead. For both bucks, check mean inductor voltage and
  capacitor current over a period. Case 36 opts into frozen-bias noise.
- **12–14, 17, 20, 23–24** cover [weak gates](../dc/README.md),
  shortcut fallback, branched [line histories](../line/README.md),
  slope constraints and charge release. For 17 the waveform difference
  from the older, denser run reached 4.18 µV at the junction and
  0.753 µV at the receiver. Both runs use interpolation.
- **15, 22, 26** check [behavioral feedback](../behavior/README.md).
  Independent time-domain integration predicts −1.5 V, 1.701074 V
  and 0.44486434 V at the requested samples.
- **16, 27, 37, 42** exercise [RF compression](../rf/README.md) and
  [passive channel fitting](../channel_fit/README.md). For 42 the
  5 pF capacitor sees 50 Ω in parallel with 100 Ω. Its single time
  constant is 166.67 ps. Extra poles cannot be identified.
- **18 and 40** check parameter derivatives. Case 18 retains the
  SDIRK2 trajectory and specializes the differentiated device graph
  after binding each card. The same 245,605 steps and identical JSON
  took 8.7 s locally versus 15.5 s before specialization. These are
  individual timings. The replay checks both a load and one diode
  derivative against centered BDF edits. See the [compact geometry
  checks](../gradients/compact.py) for 40.

### Last tick of buck commutation

Run `python3 tests/exa/replay.py out/mirch --case 3`. On `afbe1b5`
the 20 Ω buck completed but changing the load to 19.9 Ω gave
`E_STEP` at 456.47 ns. On `bb34272` the 20 Ω case failed at 556.87 ns.
A final uniform backward Euler substep can still include both sides of
the zero-current event after 512 subdivisions. The switch voltage then
depends on the fraction of that interval spent conducting.

After a failed uniform refinement, retry MOS commutation at local times
`1 − (1 − k/n)²` within the same tick. The final step lasts `1/n²`
of the tick. Compare consecutive graded grids, preserving the endpoint
and interior excursion checks. A graded grid alone can miss an earlier
event. On 19.9 Ω it failed at 104.83 ns. Keeping uniform refinement
first resolves all three loads. At 560 ns both switches are off with
zero winding current, so the voltage across the winding also vanishes.
The 20 Ω output at 2 µs is 0.777920695 V, within 6 nV of `afbe1b5`.
This calculation does not resolve the physical switching interval
inside a clock tick.

## Six open cases

| Cases | Evidence and separate controls |
|---|---|
| 01 | The private BSIM4 charge matrix approaches a fold. At the accepted bias the effective gate coefficient changes sign within ±1 µV of drain bias. An 800 ps ramp completes. |
| 02, 25 | A tenfold reduction in gate perturbation leaves almost the same charge gap at inversion onset with capMod=0. The controls explicitly request capMod=2. See [model evidence](../../models/bsim4/README.md). |
| 11 | The ideal gain-200 source reaches −8.04 MV around 10.57 ns. Limiting the drive to 0–5 V leaves the bandgap off. The 1 MΩ and 2 kΩ divider predicts 9.98004 mV. |
| 21 | The accepted intrinsic drain voltage difference at `Ms9` reaches 888 V with a 1.8 V supply. Check that bias and the model warning whether the retry stops at `E_STEP` or `E_TIME_RESOLUTION`. The [bounded control](bounded_filter.cir) adds 10 MΩ across each feedback capacitor and limits the two amplifier outputs smoothly. At 200 ns the −40 °C control reaches 0.726119 V. A second control at 27 °C with simpler contacts checks SDIRK2 against BDF through two one-tick clock intervals (0.730935 V at 200 ns). |
| 32 | The five-harmonic amplifier still fails the gate-current check, including with a series ammeter, inductor or gate resistance. The [phase sweep](../../docs/history/rf.md#can-a-resolved-current-pulse-still-give-the-wrong-gain) recovers 230.92 mV at orders 31 and 63. Compare gate and drain with settled one-tone and two-tone transients. |
