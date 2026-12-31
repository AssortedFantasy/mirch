# Yotta circuit replays

The external Yotta campaign found 24 synthetic circuits that failed at
`7e7b02a`. All 25 reported commands reproduced here. Both methods on
case 03 count. The original filenames record the reports, including
some guesses about the cause. Use a [BSIM4 build](../../docs/models.md)
for 06 and 07. The other cases run on the core build.
The next campaign is [Quetta V2](../quetta/README.md).

```sh
python3 tests/yotta/replay.py out/mirch-models --jobs 5
python3 tests/yotta/replay.py out/mirch --case 1 --case 3 --case 16
```

The [runner](replay.py) replays each deck with the reported method
and default step budget. It builds Touchstone files in private temporary
directories. Some checks run additional measurements, variants or tighter
tolerances. Keep this campaign off the default test path. The timings
include controls and depend on concurrent load.

## Power and feedback

* **01, 15.** Holding the inductor currents leaves a secondary island
  with no voltage reference. Its common voltage follows from differentiated
  KCL with the full inductance matrix. In both decks
  `i(Lo) + i(Ls1) - i(Ls2) = 0`. The identical mutual terms from the
  primary cancel, giving `v(s1) + v(s2) + Ls*(1-k)/Lo * v(Lo) = 0`,
  where `v(Lo)` is the drop along the output inductor. Test these identities
  through commutation. With 100× tighter tolerances, 01 moved less than
  2 nV at 58 µs. An externally driven bridge needs its own check. Applying
  the incremental constraint to just one node in [Exa 06](../exa/README.md)
  trapped a real imbalance as the junctions turned off.
* **02, 04, 15.** The pulsed MOS converters 02 and 15 now use BDF
  automatically. Tightening tolerances 20× moved both output samples by
  less than 0.2 µV, yet the flyback secondary at 2 µs moved 6.86 mV
  with the [junction-aware controller](../../docs/history/bdf.md#floating-mos-gates-and-nonlinear-ringing)
  (6.46 mV at `e749ae1`).
  For 04, explicit SDIRK2 and refined BDF both find 56 rising crossings
  of `v(s1)` from 2.7 to 3.1 µs. Their last crossings differ by 7.7 ps.
* **03, 16.** [Floating tank returns](../switch/README.md#floating-plates-and-junction-contacts)
  remain observable even when the capacitor conductance overwhelms both
  switch conductances. Refined BDF gives 10.244517 V and −0.175648 V.
  Case 16 repeats with reversed capacitor pins at tenfold tighter
  tolerances. In ngspice 42 the stock MOS1 bulk junctions change the
  circuit. Using equivalent square-law channels with the explicit diodes
  preserved gave agreement within about 2 mV across 20 ps step controls.
* **13, 14.** The original controller outputs are pinned at minimum duty.
  Raise the reference to 10.8 V. At 95 µs the PI and PID outputs now
  differ by 48.75 mV. Substituting `(v(out)/Rload - i(L1))/Cout` for
  the error derivative changes the PID result by 1.4 µV.
* **17, 18.** Check inverter RMS current and the multiplier's final ramp.
  Refined BDF gives 0.454942 A and 69.371677 V. Explicit SDIRK2 retains
  [charge and conduction checks](../diode/README.md#internal-contact-current).
* **19, 20.** A peak alone misses a failed latch or a stopped oscillator.
  Test the SCR before firing, after gate release and after commutation.
  Time the fifth and sixth rising edges of the astable. The separation
  is 30.996 µs.
* **21.** Squaring the unclamped law gives the negative root −90 mV.
  Zero fails the clamp. The [behavioral checks](../behavior/README.md#clamped-positive-feedback)
  also exercise changed polarity, multiple solutions and absent roots.

## RF and channels

* **05, 23.** Test [oscillator shooting](../../docs/shooting.md) against
  periods of 1.216483 ns and 1.047832 ns from settled transients.
  Check the nonzero swing, inductor volt-second balance, combined supply
  currents and phase. Repeat 05 with a different voltage crossing.
* **06, 07.** A short transient supplies a starting waveform for Newton.
  The 31-harmonic amplifier gives 230.921 mV. The five-harmonic
  [Exa 32](../exa/README.md) still trips the omitted-current check.
  For 07 the 5×5 solution differs from a settled transient by 1.3% at
  the fundamental. At 9×9 this falls below 0.4 µV. The Exa runner
  compares the gate, drain and intermodulation responses.
* **08, 22.** Ideal opposing drives cancel exactly at the mixer's
  output. The [RF checks](../rf/README.md) break the symmetry to test
  nonzero conversion. The recovery diode's fifth harmonic at order
  15 was 0.33% below the settled transient in magnitude. Its complex
  coefficient moves 3.1% at order 17, so the original command now
  returns `E_HB_ORDER`. The replay checks this diagnostic and compares
  order 127 against a 2 µs transient. The fifth harmonic agrees within
  2 µV of 176.345 mV. Halving the transient step from 20 to 10 ps
  changes the magnitude by less than 5 nV.
* **09–12, 24.** Require a passivity certificate and check held-out
  S parameters after fitting. On 401 additional linearly spaced points,
  the worst absolute error was below 1e−15 for 09–12 and 0.00201 for 24.
  The [finite-band line fit](../channel_fit/README.md) has a direct
  transmission term of 0.3064. A good frequency match here cannot
  establish a 150 ps first arrival.

## Remaining limits

The automatic and explicitly requested runs in the replay finish on
Linux x86-64. Other method choices can exceed the default million steps.
Examples include trap on 01, 02 and 15, and SDIRK2 on 02, 15, 19 and
20. The explicit trap run on 01 completes in about 1.4 million steps.
Measuring additional internal currents can increase the work needed
to resolve those waveforms. Unscheduled switch controls still require
SDIRK2. A converged harmonic balance solve can still need more harmonics.
