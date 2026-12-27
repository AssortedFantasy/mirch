# Keep the existing RC and give the capacitor a discharge path

Keep Rcharge = 15 kΩ ±1% and Cstore = 10 nF ±10%. Add a **stock diode
with its anode at reset**. Connect its cathode (band) through **1.2 kΩ
±1%** to rail, in parallel with Rcharge. Leave the input load alone.
The diode blocks rapid charging on startup. During the outage the
capacitor discharges into the rail through the new resistor.

## Reproduce

From the repository root with Python 3.10+ and the offline build, run

```sh
out/mirch run bench/handoff/replay/fix.cir
python3 bench/handoff/replay/verify.py
```

The first command shows the nominal circuit. The second checks the original
nominal board, then overwrites `out/handoff/results.csv` on success. The
32 corners are H = 1.62 or 1.98 V, Rin = 1 or 10 MΩ, Rcharge = 14850 or
15150 Ω, Cstore = 9 or 11 nF and Rdis = 1188 or 1212 Ω in every combination.
The independent reference is H even during the outage. The stock model
uses IS = 100 nA, N = 1.1 at 27 °C. No additional tolerances on the
specified loads or diode were assumed.

Each corner runs twice with SDIRK2. The base deck uses a 100 ns step cap,
rtol 1e-6 and atol 1e-9 V. The refined run uses 25 ns, 1e-7 and 1e-10 V.
The script requires successful solves and finite measurements with the
expected units, checks every limit on each run and flags a maximum grid
change over 1% of the smallest corresponding margin. This last check is a
numerical consistency test. The continuous bounds below are independent
of the simulation grid. Snapshot binary SHA-256 from
`out/mirch --version --json` was
`6a80e9a182ca33b438ac18363a6bb3196fc9e5f4112cb6e1cd36abc0e4670f38`.
The [independent replay](independent.md) used the same build and a separate scalar calculation.

## Observations

The original nominal board is still at 1.14429 V at 455 µs, above its
0.54 V limit. The modified nominal board reaches 0.16335 V there. Across
both grids the most adverse window extrema and smallest absolute margins
are shown below. A ratio and a voltage margin can come from different H.

| Window (µs) | Requirement | Worst observed | Minimum margin |
|---|---|---:|---:|
| 0–40 | reset/H < 0.30 | 0.253265 | 75.71 mV |
| 240–400 | reset/H > 0.70 | 0.755937 | 90.83 mV |
| 455–461 | reset/H < 0.30 | 0.107955 | 311.11 mV |
| 700–800 | reset/H > 0.70 | 0.773825 | 125.19 mV |
| 0–800 | supplied ≤ 2 mA | 0.132619 mA | 1.86738 mA |
| 0–800 | returned ≤ 2 mA | 1.419568 mA | 0.58043 mA |

In the CSV, negative i(Vrail) delivers current and positive i(Vrail)
absorbs it. The full transient includes the ramps. The largest grid changes
were below 85 nV and 16 pA. Only reset voltage and the required source
current enter the decision.

## Why these two parts

For the original topology with any replacement R and C, write
g = Rin/(R + Rin) and τ = (R parallel Rin) C. To reach 0.70 H requires
g > 0.70. At 40 µs even ignoring the first ramp, reset/H is at least
g (1 − exp(−38 µs/τ)). Staying below 0.30 requires τ > 38 µs/ln(7/4),
about 67.9 µs. From 400 to 455 µs even an instantaneous cut to zero
leaves more than 0.70 exp(−55 µs/τ), requiring τ < 55 µs/ln(7/3),
about 64.9 µs. The same time constant cannot do both jobs.

A diode directly across Rcharge can clear reset, yet **returns 17.82 mA**
at the falling ramp in this corner. Reproduce that rejected alternative with

```sh
sed '/^Rdis/d;s/Ddis reset cathode stock/Ddis reset rail stock/' bench/handoff/replay/fix.cir |
  out/mirch - H=1.98 Rin.r=10Meg Rcharge.r=14850 Cstore.c=9n tran.maxstep=25n tran.rtol=1e-7 tran.atol=1e-10
```

## Independent continuous checks

The capacitor starts discharged. Passivity keeps reset voltage v between
0 and H because the net current at either boundary points inward. Each
branch between rail and reset therefore has at most H across it. Use
H in [1.62, 1.98] V and write x = v/H.

* **Current.** The diode and its resistor always drop voltage in the same
  direction. Total rail current magnitude is at most
  1.98 V × (1/14850 Ω + 1/1188 Ω) = 1.80 mA, including during ramps.
* **Initial low.** Bound the rail by H from time zero, neglect load loss
  and allow 100 nA reverse leakage to charge the capacitor. The upper
  envelope through 40 µs has x ≤ (1 + 14850 Ω × 100 nA / 1.62 V)
  × (1 − exp(−40 µs/(14850 Ω × 9 nF))) < 0.259.
* **Both highs.** Starting from zero at the end of each rise gives a
  lower bound. While the rail is H, diode leakage can only help. Take
  R = 15150 Ω, L = 1 MΩ and C = 11 nF, minimizing net charging while
  the bound rises. At least 237 µs of full supply precedes either high
  window. Thus x ≥ L/(R+L) × (1 − exp(−237 µs × (1/R+1/L)/C)) > 0.752.
* **Outage low.** The diode carries at most 1.98 V/1188 Ω forward.
  Shockley's equation bounds its forward drop by
  1.1 × (kT/q) × ln(1 + 1.98 V/(1188 Ω × 100 nA)) < 0.277 V at 300.15 K.
  From 401 µs assume v = H initially and ignore all other discharge paths.
  Above 0.277 V the new branch removes at least (v − 0.277 V)/1212 Ω.
  Below that level v cannot increase with rail at zero. After 54 µs,
  x ≤ b + (1 − b) exp(−54 µs/(1212 Ω × 11 nF)) < 0.186 with b = 0.277/1.62.
  This holds through 461 µs.

These results assume the given rail waveform, including a source capable
of sinking the returned current without lifting the rail. A real regulator
may leave the rail floating. That would require a rail model and another
test. Diode charge, breakdown, temperature variation and board parasitics
are outside this idealized assessment.

## What if the rail stops absorbing current?

The original test holds the rail at zero. Now disconnect its driver
immediately after the prescribed fall at 401 µs. During the next 60 µs
only a resistance B connects the rail to ground. Assume no rail
capacitance. This changes the board model outside the original brief.

The [script](verify.py) measures capacitor voltage at the cut, transfers
that one state to [the released circuit](release.cir) with `Cstore.ic`
and repeats the outage test. The reset pin must be below 0.30 H by 455 µs.
Across the same 32 corners and both grids we find

| Off-state B | Reset/H at 455 µs | Decision |
|---:|---:|---|
| 100 Ω | 0.0811–0.1150 | All pass |
| 10 kΩ | 0.5599–0.6093 | All fail |

Why can we trust the direction even between the corners?

* **Weak sink.** By 400 µs x exceeds 0.752. During the 1 µs fall, current
  out of C is at most 1.80 mA through the charging network plus 1.98 µA
  into Rin. Even with C = 9 nF and H = 1.62 V this leaves x above 0.6284.
  After release the rail voltage lies between zero and v. With a 10 kΩ
  sink the total discharge current is therefore at most
  v × (1/10 kΩ + 1/1 MΩ). After 54 µs x still exceeds
  0.6284 × exp(−54 µs × (1/10 kΩ + 1/1 MΩ) / 9 nF) > 0.342.
* **Strong sink.** With 100 Ω the rail can rise by at most
  100 Ω × 1.80 mA = 180 mV. Reuse the outage bound above with
  b = (0.277 + 0.180)/1.62. It gives x < 0.295. The voltage continues to
  fall during the rest of the low window.

In the reduced model we can transfer one voltage because only one part
stores energy. A supply capacitor, diode charge or active regulator would
change the state that must be carried across the interruption.
