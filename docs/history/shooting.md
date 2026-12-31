# Periodic steady state case histories

> Historical evidence. Timings, solver choices and failures refer to the
> revisions tested. See the [current guide](../shooting.md) before replaying.

## Growing seed and warmup

The [unit-circle regression](../../tests/pss/check.py) has
`dr/dt = r(1−r²)` and `dθ/dt = 2π` in microseconds. One turn maps the
radius to `F(r) = er / √(1+(e²−1)r²)`. Start so that F′ is one at the
second rising crossing. The radial Newton correction divides by
`1−F′` even though the attracting orbit has radius 1. At `e749ae1`
this case lost its rising phase. Both cycle solvers now recover a 1 µs
period and 2 V peak-to-peak swing within 5 ps and 20 µV.

In the [Colpitts test](../../tests/pss/colpitts.cir), a 1 µs warmup
exhausted all 12 trials at `9cc8025` because the first shift disabled
the [longer warmup retry](../shooting.md#when-the-first-cycle-is-still-growing). Run `out/mirch pss tests/pss/colpitts.cir --warmup 1u
--rise c 5 --probe c`. Three shifted steps and a retry from 4.077 µs
now give 96.17967 ns and 12.13532 V peak to peak in six total trials.
The collector averages 5 V within 1 µV as required by inductor
volt-second balance. With `--warmup 1.55u tran.maxsteps=70000` the first
two shifted steps worsen both tests, then the orbit closes without a
retry. An immediate restart would exhaust this budget.

For a separate check in ngspice 42 use `.tran 10p 12u 10u 10p` and
`.options reltol=1e-7 abstol=1e-12 vntol=1e-9`. Measuring ten cycles
between the first and eleventh 5 V rises after 10 µs gave 96.1795 ns
per cycle. The swing over the last microsecond was 12.13526 V.
This checks the simulated orbit with the same transistor parameters.

## Floating RC pair

In the [floating RC pair](../../tests/pss/check.py), a 1 MHz current drive
sets the differential voltage while two saturated MOSFETs constrain
the common mode. At `e749ae1` the second trial stalled after one step
of 1.59 × 10⁻²⁴ s with 500 pF and 1.95 × 10⁻²² s with 3 nF. Only the
first step size rounds away at 1 µs. After one projection, both starting
voltages agreed with the RC phasor and square-law current balance to
within 2 µV in both cases. Run `python3 tools/test.py cli/pss`.

## Biased passive tank

The [motion check](../../tests/pss/check.py) rejects the decaying oscillation.

At `23a2f1d` it exhausted all 12 trials. The motion check stopped it
on trial two.

## Reproduce and challenge

```sh
python3 tools/test.py cli/pss
python3 bench/pss/check.py --mirch out/mirch --json
python3 tests/transient/ring.py out/mirch out/references/bin/ngspice-47 --report
```

The [Yotta replays](../../tests/yotta/README.md) include two oscillator
starts that failed at 0 s on `7e7b02a`. Run
`python3 tests/yotta/replay.py out/mirch --case 5 --case 23`. With
10 ns of startup and a 1.8 V rising threshold the coupled tanks gave
1.216483 ns and 1.48608 V peak to peak at `ip`. The varactor tank gave
1.047832 ns and 1.84134 V at `op`. Each loaded inductor requires a
mean output of 1.8 V by volt-second balance. Both cycles stayed within
1 µV of this value. Moving the threshold to 1.6 or 2.1 V changed the
period by less than 1 fs.

For a separate transient check, keep the devices and kick, replace the
experiment with `.tran 0.5p 200n 0 0.5p` and set
`.options reltol=1e-6 abstol=1e-11 vntol=1e-8` in ngspice 42. Measure
the swing from 190 to 200 ns and divide the time from the first to
sixth rising crossing in that window by five. This gave 1.216483 ns
and 1.48607 V, then 1.047833 ns and 1.84134 V. The 1.57 V swing at
`ip` from 10 to 30 ns includes startup overshoot. Agreement here checks
the circuit models in these decks, without establishing hardware accuracy.

### Compact coupled tanks

Quetta v2 cases 11 and 12 use two 10 nH windings per 2 pF
differential tank. With no device loading the differential mode
predicts `2π√(2LC) = 1.25664 ns`. Inductor volt-second balance requires
each tank node to average the supply on any closed cycle.

Run these in the reproducer directory with the mixed executable
and the CMG 107 module. Case 11 also needs the ASAP7 TT card.

```sh
"$MIRCH" pss 11_pss_asap7_qvco_t0_E_SINGULAR.cir --osdi "$OSDI" \
  --warmup 10n --rise ip .7 --probe ip --wave
"$MIRCH" pss 12_pss_bsim4_igc_qvco_timeout.cir \
  --warmup 10n --rise ip 1.2 --probe ip
```

At `e749ae1`, case 11 retried from 30 ns of startup and the Newton
step proposed changing `qp` by −26.6 V. The next trajectory failed
with a singular pivot at local time zero. Four continuation steps
gave 1.2465474 ns and 0.651025 V peak to peak at `ip` in 11 trials.
At the 0.7 V rise, `qp` was 0.33414 V. All four means were within
3 nV of 0.7 V. Moving the level to 0.695 or 0.705 V or halving
`tran.rtol` changed the period by under 1 fs. Extend the original
transient to 140 ns and inspect its last full cycle for a check on
branch selection. That gave 1.246567 ns, 0.65195 V peak to peak and
0.33465 V at `qp`. This comparison shares the device models and
integrator.

Changing the phase to `--rise qp .7` exposed an additional problem.
On trial eight the first step lasted 2.10 × 10⁻²⁵ s, about one tick
at the cycle period. The tangent replay on the local clock failed its
backward error test. Adding the first stage duration to the period
rounded back to the period. Using this as a warning of poor scaling
triggered one restart projection.
The resulting period was 1.246547411 ns. At the `qp` rise, `ip` was
1.01972 V, consistent with the same rotation of the two tank voltages.

Case 12 exceeded 35 s at `e749ae1`. The initial predicted log-period
change was +19.62. Both seeds now fail the correction bound and the
solver returns `E_PSS`. In a 140 ns transient with 1 ps maximum step,
the final rise through 1.2 V was at 19.65 ns. For ngspice 47, use
`.tran 1p 140n 0 1p` and `.options reltol=1e-6 abstol=1e-11 vntol=1e-8`.
The last rise was at 36.21 ns with Gear and 33.41 ns with trapezoidal
integration. The startups disagree. None of these runs demonstrates
a repeating cycle at the selected crossing, and they cannot exclude
a different periodic solution.

### Earlier comparisons

Starting from `47fcc29`, one Linux x86-64 run with the first shooting solver
took 5.32 s for nine cold processes including JSON consumption. Peak
child RSS was 13,568 KiB. It ran on a shared host. Times are a single
observation, with no speed guarantee.

| Circuit | Measured result | Independent check |
|---|---|---|
| Ideal 500 kHz PWM | Two iterations, 1,130 accepted steps, 4.42 ms. Mean 4.80000005 V, ripple 6.548011 mV | Duty × input = 4.8 V. [Ideal LC arcs](../../lab/periodic/README.md) give 6.548431 mV for instantaneous edges. The deck has 1 ps ramps. A 1,000-cycle transient took 117.5 ms and gave 6.548014 mV. |
| Feedback buck | Three iterations after 60 µs warmup, 3.270503 V, 26.486 mV ripple | Mean inductor current matches load within 20 µA. Mean switch voltage matches output plus winding drop within 50 µV. The 5 Hz line gain is 0.00516130 V/V. Two ±50 mV line edits give 0.00516126 V/V. |
| Synchronous MOS buck | Three iterations from DC, 4.852731 V, 6.026 mV ripple | Same two conservation checks with its own DCR and load. The floating gate's algebraic current jumps at slope changes. |
| Three-stage CMOS ring | Three iterations, period 189.59910 ps | ngspice 47 at 20 fs, (rise 10 − rise 5)/5 = 189.59872 ps with explicit gate capacitors. |
| Nonlinear LC tank | Four iterations, period 6.28712 ns, swing 2.30952 V | With μ = G√(L/C) = 0.1, weak damping gives period ≈ 2π√(LC)(1+μ²/16) and fundamental power balance gives swing ≈ 4/√3 V. |

The startup length in the ideal comparison is fixed. It is not the
minimum needed for every error target. The feedback circuit still pays
for 30 real startup periods. Replacing both startup ramps with their
final DC values failed the bias solve. Compressing the ramps to a few
cycles also failed during shooting. Retain the original ramps and
allow additional warmup when the initial orbit is too far away.

Both solvers allow 12 Newton trials and 8 million unknown-step pairs per
orbit. The direct solver handles up to 128 unknowns. The deck's `maxsteps`
applies across warmup and all trials. PAC and PNoise allow 0–32 bands
per side, with F at most 64/T. Use SDIRK2 and continuous device laws.
Delayed lines, latched switches, moving storage, explicit
behavioral time, node jumps outside the supported projections, some ideal algebraic constraints
and damped SIN drives are unsupported. PULSE edges including
the delay must fit within a cycle. Time derivatives across discontinuous
device events and arbitrary oscillator phase noise remain open.

## Gate feedback and periodic closure

```sh
out/mirch pss tests/pss/feedback_gate.cir --period 5u --warmup 400u --probe y --pac Vin 1k 1
out/mirch pss tests/pss/feedback_gate.cir --period 5u --warmup 20u --probe y --pac Vin 1k 1
```

The longer warmup can leave the control saturated. A 25 ns pulse
restart finds a 4.956484 V mean output. The shorter warmup reaches the
same orbit directly. Zero net winding flux requires equal mean switch
and load voltages. Zero net compensator charge requires the mean
control to be 250 V minus 50 times the mean output. The test also
compares the complex upper and lower sidebands to catch a phase shift.

On the original consolidated 03.02 circuit with its feedback divider,
the warmup stalled at 0.65 ns on `e0ede08`. With the pulse restart the
5 µs orbit closes in five trials. Tightening both tolerances tenfold
changes the 4.956484 V mean by 0.17 nV and the 9.35143 mV ripple by
35 nV. The contraction check returns zero. A longer transient can give
a substantially different average, as in the [startup check](bdf.md#smooth-floating-pwm-with-gate-capacitance).

## Driven circuits with sensitive starting currents

Run `python3 tests/pss/driven.py out/mirch` for the rectifiers or
`python3 tests/pss/driven.py out/mirch-models --bsim4` to include the
inverter. The three original cases took 22.8 s together on a shared CPU.
These checks are opt-in.

The Yocto reports 07, 08 and 26 at `9b484b9` exposed three different
failures. The direct inverter alternated between final intervals of
22.6 and 44.3 ps. The resulting 65 pA gate current change exceeded
twice the closure tolerance. The bridge predicted an 83 V forward
junction voltage during a ringing interval. Moving the boundary by
79.4642 µs supplied a seed for two final trials at the requested zero
crossing. The four-section multiplier's third trial worsened both
closure tests. Trying half the update recovered convergence.

| Circuit | PSS mean | Scaled residual / correction | ngspice 42 Gear mean |
|---|---:|---:|---:|
| 10 MHz CMOS inverter | 0.91161938 V | 1.41e-10 / 1.41e-10 | 0.911608 V |
| 10 kHz transformer bridge | 6.31407725 V | 0.0315 / 0.0314 | 6.314084 V |
| 100 kHz multiplier | 76.96256118 V | 0.0469 / 0.3266 | 76.96260 V |

For the comparison use the same components and
`.options method=gear reltol=1e-6 abstol=1e-12 vntol=1e-8`.
Average the final cycle at 1 µs, 15 ms and 8 ms respectively, with
output interval and step cap 10 ps for the inverter and 10 ns for the
rectifiers. The multiplier's original transient ends at 500 µs during
startup. Tightening both PSS tolerances fivefold changed its mean by
70 µV. Starting the bridge at 625 µs instead of 600 µs moved its mean
by 4 nV. Its ringing secondary voltage is much more phase sensitive.
Agreement in the load average alone gives no bound on that waveform.

Independent checks use zero net insulated gate charge and winding flux,
and mean diode currents from capacitor charge balance. The tests also
check the returned bridge phase. The 600 µs case needed 738,769 accepted
steps across warmup and six trials. At 500,000 steps the fifth trial
failed with `E_STEPS` and returned no orbit.
