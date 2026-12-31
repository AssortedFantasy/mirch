# Periodic steady state in the time domain

Use `mirch pss` on a transient experiment to solve for **one repeating
cycle**. It uses the same devices, ICs, startup sources, tolerances and
step limits. It replaces the experiment's measurements with periodic
state summaries. For startup overshoot, load steps or recovery time, keep
running the ordinary transient.

With `tran.method=auto`, the warmup uses the ordinary transient
integrator selection. `stats.warmup_method` reports `bdf` or `sdirk2`
when a warmup runs. Set `tran.method=sdirk2` to force SDIRK2 throughout.
Every orbit trial and tangent replay uses SDIRK2. Startup and all trials
share the transient step limit. Different startup grids can seed different
orbits when a circuit has several periodic solutions. A settled BDF
seed can also retain a small offset relative to the SDIRK2 orbit.
If a driven first cycle closes with more than 1% of a correction tolerance
and the remaining step budget covers another cycle at the observed cost,
Mirch applies the correction once and checks closure again.

A saturated feedback loop can predict a gate voltage incompatible
with the charge held after a large Newton correction. If projection
fails with `E_SWITCH` before the first stage of that trial, a circuit
driven by a single undelayed voltage pulse can retry once. Solve bias
at the midpoint of the final ramp, then follow its remaining half and
low plateau to the original phase zero. `stats.pulse_restart_s` reports
the duration of this additional seed calculation, which shares the
step budget. All orbit and small-signal calculations retain the full
pulse. This can find an orbit far from the startup trajectory.
Check `contracting_power` before interpreting closure as settling.

```sh
out/mirch pss examples/pss/pwm.cir --period 2u --probe out --wave
out/mirch pss examples/power/buck.cir --period 2u --warmup 60u --probe out
out/mirch pss tests/transient/ring.cir --rise a .9 --warmup 400p --probe a
out/mirch pss examples/pss/tank.cir --rise tank 0 --warmup 16n --probe tank
```

* For a periodic drive, give a common period of all PULSE and SIN
  sources. A rounded period can miss an integer cycle count. For example,
  a 13.56 MHz SIN spans 1.000000000212 cycles in 73.7463127 ns. Mirch
  reports the mismatch and gives a full-precision period for that source
  (here `--period 7.3746312684365786e-08` in a `.cir` command).
* With a repeating PULSE, warm up for an integer number of the requested periods.
  A pulse may extend across the orbit boundary if its first rise occurred
  in time to supply that tail. For example, `pulse(0 5 60u 1u 1u 48u 100u)`
  first returns low at 110 µs. At zero warmup the drive starts at 0 V
  and ends at 5 V. With `--period 100u --warmup 100u`, the orbit starts
  at 5 V and reaches 0 V after 10 µs.
* Warm up through the last PWL knot and every SIN delay. For an undamped
  SIN, the orbit starts at the actual post-warmup phase. For example,
  1 MHz with 250 ns delay and 30° initial phase starts the orbit at
  −60° after 2 µs of warmup. Later cycles use each PWL's constant tail. For example,
  the feedback buck's last load ramp ends at 50.1 µs. Stopping warmup
  at 50 µs would solve a different circuit. Without startup sources,
  warmup defaults to zero.
* For a [clamped DC start](transient.md#transient-steps-and-initial-state),
  set positive `--warmup` with `.ic`, or warm up past `current_ramp` with
  `.prebias`. Only the warmup uses the clamps. The signed DC currents
  appear in `stats.ic.clamps` or `stats.prebias.clamps`. A DC clamp
  across an ideal inductor must respect the DC short. Use a finite PWL
  current kick to excite a tank whose DC voltage is fixed. Equivalently,
  `Ikick outp outn pulse(0 1m 0 50p 50p 200p)` fires once and returns
  to zero at 300 ps. Give it time to finish before `--warmup` ends.
  A seventh argument, even `1` for one second, makes it a repeating
  drive and rules out an autonomous orbit.
* For a free oscillator, specify a node and rising voltage level. The
  warmup must capture two rising edges after both the last PWL knot and
  any prebias current ramp. These seed the full state and period.
  Newton solves for both, holding the starting phase at this crossing.
  Choose a level crossed once in each direction. The solver checks for
  a rising departure, substantial swing through the level and one falling
  edge on the accepted samples.

  Two crossings can occur while the amplitude is still growing. An
  oscillator trial can lose phase, need an excessive correction or
  fail numerically after a Newton step. Mirch can then retry once
  from the original startup with up to 32 more estimated
  periods of warmup, capped at the transient stop time. The initial
  warmup must still capture two crossings. Both attempts share the step
  and Newton trial limits. On a retry, `stats.initial_warmup_s` gives the
  requested duration and `warmup_s` gives the duration that supplied
  the new seed. Set the transient stop time equal to the requested warmup
  to disable this retry.
* Commands emit JSON. Use `solve` first. On success, `states` gives each
  unknown's start and end, sampled min/max and a two-stage quadrature
  mean in SI. For a node driven directly by a grounded ideal SIN voltage
  source, the extrema and mean come from the full sinusoid, including
  peaks between samples. `--probe NODE` also gives `mean_v` and `ripple_pp_v`.
  Add `--wave` for accepted [time in s, voltage in V] pairs in
  `wave_s_v`. Sampled extrema can miss peaks between samples. Refine
  `tran.maxstep`, `tran.rtol` and `tran.atol`. Checked experiments use
  dimensioned quantities such as `--period 2us` and `--rise out 900mV`.

## Compare edits in one process

A [stream](stream.md) can alternate shooting with ordinary transient
measurements. Place edits before `--pss` and give the complete orbit
request on each row. With `--reuse`, a dash uses the most recently
bound source. The solver starts each orbit from its own experiment.
This keeps an edited device, a failed phase search or a new period
from affecting the next row.

```sh
out/mirch --stream --reuse --record <<'ROWS'
signal examples/pss/mixer.cir --pss --period 1u --warmup 2u --probe out --pac Vsig 100k 1
edited - Rn.r=1.5k --pss --period 1u --probe out --pnoise Rn 100k 1
nominal - --pss --period 1u --probe out --pnoise Rn 100k 1
transient -
oscillator examples/pss/tank.cir --pss --rise tank 0 --warmup 16n --probe tank
ROWS
```

For the mixer, increasing the input resistor from 1 kΩ to 1.5 kΩ
multiplies `pnoise.contribution_v2_per_hz` by 1.5. Signed transfer
coefficients remain in `pnoise.sidebands` or `pac.sidebands`.
Successful orbit rows have `analysis="pss"`, `solve="ok"` and
`status="ok"`. A malformed option gives `solve="not_run"`. Failure
to find the requested orbit gives `solve="failed"` without states.

For a standalone record, run
`out/mirch pss examples/pss/tank.cir --rise tank 0 --warmup 16n --record`.
In either mode `record.request.analysis` starts with `--pss` followed
by the exact option tokens in order. The record stores edits separately
in `record.request.overrides`. Use `--record-inputs` for source fingerprints
alone. Select recording on the command line, outside any stream rows.

## Which cycle returned?

Write the time-domain flow as Φ. The Newton system is
`(I − dΦ/dx) Δx = Φ(x) − x`. The autonomous case adds a column for
`−dΦ/dlog(T)` and a row for the phase condition. Each trial runs the
ordinary adaptive SDIRK2 solver. Replay the two accepted stages of each
step on its frozen grid, propagating charge variations through the
actual device Jacobians. This includes transistor gate charge, branch
flux and the time-varying operating point of smooth behavioral equations.
One factorization per stage serves every active tangent column.

Changing the final interval can change an algebraic source current
enough to prevent closure. If a Newton update fits within `sqrt(rtol)`
state scales, the next trial proposes the previous accepted times.
For a free oscillator these times scale with the updated period, subject
to the step limit. Each trial recomputes both stages and can reject or
subdivide intervals under the usual tests. A noise refinement discards
these proposals and builds an independent grid.

### When the first cycle is still growing

For a high-Q oscillator, compare the peak-to-peak swing in two late
windows before choosing the warmup. The passive amplitude decay time
Q/(πf) is about 400 µs for Q = 12,566 at 10 MHz. The active loop sets
the actual growth rate. Two crossings in the first 30 µs can still
describe a tiny startup oscillation. Extend the transient stop time
and the warmup together. Check the accepted step count before raising
`tran.maxsteps`.

When the full oscillator correction exceeds one state scale, Mirch
tries `(1+σ)I − dΦ/dx` in place of the Newton state block. This steps
along the predicted cycle drift, leaving the phase equation and
period column intact. It starts with σ = 1/8 and multiplies by 1.5 up
to a limit of 16. A state scale is its cycle peak plus the absolute
tolerance divided by `rtol`. Log period has unit scale. A shifted
step must fit a third of each scale and the 0.25 log-period step
limit. Subsequent trials prefer the full Newton step once it fits
the smaller bound. `stats.continuation_steps` counts shifted steps.
An unresolved pivot or stalled GMRES solve can also start continuation
when the cycle drift exceeds tolerance. This matters near unit radial
gain, where even a parts-per-million change in initial amplitude can
determine whether the unshifted solve returns a finite step. Only a
successful **unshifted** correction can establish closure. Driven solves
and failures during trajectory evaluation keep their original errors.

If the residual and correction both increase while a full step
still exceeds a third of a state scale, the solver can retry from
a longer warmup. A growing oscillation can briefly worsen both tests.
Once continuation begins, Mirch allows three shifted steps before
using this trigger again. The count excludes any update discarded
to restart. An unbounded correction after all retries gives
`E_PSS`. A long interval without a rise can indicate an old pair of
startup edges. Inspect the transient before changing the phase level.

### Restarting on a crossing

Interpolating an oscillator crossing or taking a Newton step can violate
a nonlinear device's algebraic constraints. A trial can take tiny steps
and then stall near zero. If integration fails before reaching the first
accepted time of the previous cycle trial, Mirch retries once. It solves
for instantaneous current balance at fixed charge and flux, as at a
switch event. This also applies when no step succeeds after a Newton
update or a crossing interpolation. An oscillator gets this retry if
adding the first SDIRK stage to the period leaves the time unchanged,
even when the endpoint advances one tick.
`stats.restart_projections` counts the retries. On a driven circuit,
projecting every trial can prevent closure because the current after a
PULSE corner may differ from the arriving current.

If a driven Newton update increases both the residual and the full
correction when the residual already exceeds tolerance, Mirch tries
the midpoint of the update once. A correction exceeding a whole state
scale can also cause a device evaluation error before the first step
of the next trial. Mirch then retries with a displacement of one third
of a state scale, with one exception for sinusoidal drives.

When all active drives are SIN, Mirch can first move the shooting
boundary to the end of the widest interior step. A ringing voltage
may be clamped there. `stats.sine_restart_s` gives this temporary
offset relative to the requested start. Once the drift and correction
fit within `sqrt(rtol)` state scales, interpolation supplies a new seed
at the **original phase**. Only a fresh cycle at that phase can pass
the two closure tests or supply the response. This change of phase can
happen once per solve. All retries count toward the same step and trial
limits. `stats.continuation_steps` counts the midpoint, reduced and
shifted updates.

A driven Newton correction larger than a whole state scale can also
leave the solver taking very short steps at startup. Mirch reports a
stalled trial with `E_PSS` when **both** its accepted and rejected
interval counts reach the previous complete cycle's step count before
covering even `period / maxsteps`. This work limit can reject a genuine
fast transition. It does not establish instability or rule out an orbit.
Compare the transient at equal drive phases and inspect the size of the
reported correction before choosing another warmup.

With `--period` and `--probe`, a step limit or stalled restart after
a complete trial also reports that trial's step count, probe drift over
the period and full Newton correction. The drift sums the unrounded
SDIRK2 increments. The correction estimates how far to move the starting
voltage and can be much larger. For the [Ronna op-amp](../tests/ronna/README.md#still-open)
they are −2.65 mV and −1.41 V. A failed solve returns no orbit.

The projection supplies a new initial guess. It can move the phase node
off the chosen level. The [phase regression](../tests/pss/check.py)
uses a 1 MHz unit-circle oscillator with a nonlinear feedback voltage
`tap = x + 4(x² + y² − 1)`. Its rising zero must occur at (0, −1).
At 0.97 V initial radius, one projection moved the tap by 6 mV. The
phase equation brought it back within 100 nV.

For a sine drive in a loop of fixed capacitors, including Level 1 MOS
`cgs` and `cgd`, an ideal source current can depend on the instantaneous
drive slope. If this current feeds no device law, shooting recomputes it
from KCL on restart and differentiates the same constraint for orbit
closure. The [divider check](../tests/pss/check.py) compares current and
voltage with their phasors at three different starting phases.

For fixed linear circuits with SIN excitation, [controlled source
checks](../tests/corner/README.md#sinusoidal-drive-through-a-controlled-source)
include a source clamping a capacitor through a resistive control path
and a current driving a winding directly. The restart recovers the
instantaneous branch current or winding voltage. The orbit tangent
uses the same differentiated equations with the drive held fixed.

A DC equilibrium closes for any period. Before computing the period
derivative on each autonomous trial, Mirch checks for motion. It stops
with `E_PSS` if every sampled state range and accumulated drift fit
within tolerance and the phase swing is at most
`64 × ε × (|level| + atol / rtol)`, with ε the binary64 machine epsilon.
This is a numerical resolution check. A physical oscillator can still
need a stronger startup kick or longer warmup. A `.nodeset` guides the
DC solve and supplies no startup energy.

Keep the stricter swing check for the converged orbit. It requires more
than ten voltage tolerances on each side of the phase level. In the
[phase tap test](../tests/pss/check.py) the first trial spans only
1.57 µV and would fail a 2 µV minimum. It grows to 2.31 µV in six
trials. Conversely, the biased passive tank in that test has plenty of
crossings during warmup but loses energy at `(Vtank − Vref)² / R`.

The same check reduces the cubic tank kick from 8 mA to 500 µA. The
16 ns seed converges toward DC, which fails the phase check. Extending
startup to 100 ns recovers a 6.28713 ns cycle at 2.30952 V peak to peak.
The weak damping and power balance estimates below predict 6.28711 ns
and 2.30940 V. With the transient capped at 16 ns the same command
still fails safely. Run `python3 tools/test.py cli/pss` for these cases.

Two tests must pass at or below 1.

* `scaled_residual` takes the larger of the endpoint gap and accumulated
  stage increments, divided by each unknown's absolute and relative
  tolerance at its cycle peak. The absolute current tolerance is
  `atol / 1000`. Adding the unrounded increments protects slow modes
  whose drift disappears in a subtraction of rounded endpoints.
  For oscillators this maximum also includes the starting phase voltage
  error divided by the voltage tolerance at the requested level.
* `scaled_correction` checks the predicted state correction against those
  same budgets, plus relative period correction against `rtol` for an
  oscillator. In [the slow RC test](../tests/pss/check.py), the very
  first cycle changes voltage by less than 1 nV. Its correct cycle
  mean is half a volt.

These tests measure closure of the numerical orbit. The integration
error and time resolution remain separate. A periodic solution may be
unstable or coexist with other solutions. Try a second starting state
and twice the specified drive period. For driven circuits a positive
`contracting_power` means that power of the computed cycle Jacobian
had 1-norm below 0.99. The direct solver checks powers of two through
2³⁰ by repeated squaring. Each entry starts with a relative roundoff
allowance for two tangent stages per step. Squaring propagates those
allowances and adds dot-product roundoff before testing the norm. This
is a local numerical check. Poorly conditioned stage solves or time
discretization can still shift a nearly neutral mode. Zero means
unresolved, including plain autonomous shooting where phase is neutral.
[Oscillator noise](#oscillator-phase-noise) checks transverse decay.

For example, the [slow amplifier regression](../tests/pss/check.py) drives
a 10 ms RC at a period of 100 ns. Its ideal voltage gain of 20 makes the
full state 1-norm after k cycles equal to 21.0001 exp(−k/100000).
The first passing power of two is 524,288. This takes 19 matrix
squarings without integrating additional cycles. At 1 kHz the output
noise agrees with the filtered Johnson noise of the 10 kΩ resistor to
within 10⁻⁷ relative error. Adding an undriven growing mode still blocks
the noise calculation.

When testing divide-by-two operation, specifying twice the drive period
also admits a response that repeats every drive cycle. Use `--wave` to
compare samples one drive cycle apart. In a symmetric differential
divider, the outputs should exchange values over that interval. Check
that their difference is appreciable and compare with a long transient
from the same startup.

## Large orbits

Above 128 unknowns, Newton and periodic AC apply the cycle map to
directions by replaying the actual charge derivatives along the accepted
orbit. No dense cycle matrix is assembled. Autonomous shooting includes
the phase equation and log-period column in the same Krylov solve.
Periodic AC advances real and imaginary perturbations together.
For Newton the coordinates use the same scales as the closure tests.
For periodic AC they use 1 V and 1 mA.

Look for `stats.cycle_solver="gmres"` and `stats.krylov_products`. Each
restarted GMRES solve uses at most four blocks of 32 vectors and checks
the residual with a fresh matrix application. The largest verified
relative residual is `stats.krylov_max_relative_residual` and must be
at most 10⁻⁹. A poorly conditioned circuit can still amplify this error.
Large orbits check contraction only for PNoise. Probing a few Krylov
directions cannot rule out an unobserved unstable mode. Instead, stream
blocks of 16 basis vectors through the Jacobian and measure the complete
1-norm of its powers 1, 2, 4 and 8. The columns with zero initial
charge derivative vanish identically. Each remaining column must pass
at the same power. An unresolved check refuses the noise estimate.
This trades extra trajectory replays for bounded memory. The transposed
periodic solve then uses GMRES with a backward sweep per product.

The [regression](../tests/pss/check.py) compares a 150-section RC ladder
against backward impedance propagation. The matrix-free implementation took 11 products for shooting and PAC
together with complex gain error below 3 × 10⁻⁹ at 100 kHz. Summing
all 150 resistor contributions gave 1.2225806797 × 10⁻¹⁷ V²/Hz against
1.2225806804 × 10⁻¹⁷ V²/Hz from 4kBT Re Z at the output. An additional
test hides a growing mode from the probe and the Newton right-hand
side. The contraction test still rejects the noise calculation. A separate
nonlinear test splits every resistor of the CMOS oscillator's distributed
startup line, preserving the loading while crossing the solver boundary.

## Periodic AC and noise folding

```sh
out/mirch pss examples/pss/mixer.cir --period 1u --probe out --pac Vsig 100k 2
out/mirch pss examples/pss/mixer.cir --period 1u --probe out --pnoise Rn 100k 2
out/mirch pss examples/pss/channel.cir --period 1u --probe out --pnoise Msw 100k 10
out/mirch pss examples/pss/channel.cir --period 1u --probe out --pnoise @all 100k 10
out/mirch pss examples/pss/flicker.cir --period 1u --probe x --pnoise M1 999k 2
out/mirch pss examples/power/buck.cir --period 2u --warmup 60u --probe out --pac Vline 5 1
```

`--pac SOURCE F K` injects a unit complex perturbation into an independent
voltage or current source at F. The time convention is exp(+j2πFt).
Each signed output frequency F + k/T for k in [−K,K] has a complex
gain. Keep negative frequencies when comparing mixer phase. The signal
is infinitesimal. The original large-signal drive is unchanged.

`--pnoise DEVICE F K` selects a device. Use `@all` for all modeled noise
sources in the circuit. PNoise requires a positive contraction check.
It reports time-averaged one-sided voltage PSD at positive F, folding
input bands at F + k/T including negative frequencies. In Python use
`design.pss("1u", probe="out", pnoise=("@all", "100k", 10)).ask().row`.

For a sampled output, add `--sample-at TIME` (Python `sample_at="90n"`).
This observes voltage at that exact time once per cycle. TIME runs from
zero to T, with both endpoints denoting the cycle boundary. Choose
0 < F < 1/(2T). The result includes `pnoise.sample_at_s`. The shooting
grid lands on the sample and the adjoint observes that one accepted
voltage. A signed input band k acquires the factor exp(+j2πk TIME/T)
even in a time-invariant RC network. Consequently a sampled resistor
with no filtering has **no finite white-noise limit** as K increases.
Include the sampling circuit's actual bandwidth and check convergence.

Try the [10 MHz track and hold](../examples/pss/track_hold.cir).

```sh
out/mirch pss examples/pss/track_hold.cir --period 100n --probe out \
  --pnoise @all 10k 1024 --sample-at 90n
```

The 1 pF capacitor tracks for more than 200 time constants through
200 Ω. Successive held voltages are effectively independent with
variance kBT/C. Dividing by the 5 MHz Nyquist bandwidth predicts a
one-sided density of 8.2880 × 10⁻¹⁶ V²/Hz at 300.15 K. At 10 kHz,
K = 120, 512, 1024 and 4096 recover 67.3%, 95.3%, 99.1% and 99.999%
respectively. At K = 4096 the **continuous** output gives 2.2125 × 10⁻¹⁶
V²/Hz. It averages over the tracking interval too.

Driven `--pnoise` accepts K up to 4096 without `--frozen-compact-noise`.
PAC, frozen compact noise and oscillator projections accept K up to 32.
Above 32, Mirch accumulates nonuniform Fourier sums on an oversampled
grid and uses an FFT. It interpolates the complex exponentials only,
keeping the device physics at the accepted integration stages. The
time grid resolves the fastest requested band with at least 64 steps
per cycle. Refine `maxstep` to check time resolution separately. Both
the orbit tape and the wide noise grid have an eight-million-entry limit.
Select one device to reduce the grid size.

Each entry of `pnoise.contributors` gives a source name, noise law,
power density and signed sideband amplitudes in V/√Hz. Sum squared
magnitudes across bands and independent sources to recover
`pnoise.contribution_v2_per_hz`. Selecting one resistor also reports
the unweighted transimpedance in `pnoise.sidebands`. The mixer has a
sine LO with coefficients ±j/2, so K=0 misses nearly all the input
resistor's effect. At 100 kHz K=2 gives 8.20598 × 10⁻¹⁸ V²/Hz from Rn,
as predicted by 4kBT Rn × 0.5 / 1.01.

The implementation uses local resistor temperatures and evaluates
the continuous `VSWITCH`, Level 1 MOS and JFET channels, diode and bipolar shot
sources and [excess noise laws](../bench/noise/README.md) at each accepted stage.
[Compact noise](#periodic-compact-spectra) requires explicit opt-in.
Unknown laws fail even when selected through `@all`. A single transposed stage sweep
weights all sources and bands. Increase K independently of the time
resolution. Unrequested bands contribute nothing to the reported answer.

NJF and PJF use channel thermal power 4kBT × ⅔ × |gm| and omit gate
shot noise. Diode shot and flicker use conduction at the internal
junction voltage. Charging CJO or diffusion charge changes the transfer
without adding shot noise. An ideal diode (N=1, no BV) includes both
directions of flow even at equilibrium. Other cards use 2q|I|, which
omits equilibrium fluctuations and avalanche excess. RS adds an
independent thermal voltage in series. The same laws apply to phase
and crossing noise.

Run `python3 tests/pss/check.py out/mirch` to check these distinctions.
A reverse-biased diode passes 10 fA of conduction and about 12.5 µA
of peak charging current. Its 100 kHz shot contribution into 1 kΩ
shunted by 10 pF is 3.204 × 10⁻²⁷ V²/Hz. A separate oscillator control
puts a zero-biased junction with 1 kΩ differential resistance and a
100 Ω contact on its tuning port. Their phase powers have ratio 10.

### Flicker near a drive harmonic

The [MOS example](../examples/pss/flicker.cir) keeps a transistor saturated
while its transconductance varies as (1 + 0.5 sin θ) mS. A 1 kΩ readout
gives squared Fourier weights 1 at k=0 and 1/16 at k=±1. At 999 kHz the
lower input band is −1 kHz. Its **magnitude** enters the spectrum.
The predicted excess is
`1e-6 × (999000^−1.2 + (1000^−1.2 + 1999000^−1.2)/16)` V²/Hz,
or 1.57642 × 10⁻¹¹ V²/Hz. Keeping only k=0 underestimates it by 249×.

A static spectrum alone leaves the correlation between phases unknown.
Mirch assumes a separate stationary process per generator, with
one-sided spectrum 1/|f|^α multiplied by a periodic amplitude. It
takes the square root of the instantaneous 1 Hz power, signed by the
current for current-dependent excess noise and by normalized drain bias
for gm-dependent noise. Thus a resistance fluctuation reverses its
voltage when the bias current reverses. The complex stage contributions
sum **before** applying |F + k/T|^(−α/2). White spectra have α=0.
Positive exponents appear as `frequency_exponent` in the reply.
A requested DC fold of a colored source fails. The model supplies
no low-frequency cutoff or measurement duration.

Near a drive harmonic, projection error in a canceled band can outweigh
every real contribution. If a colored source's RMS spectral amplitude
is below 0.001 of the fully coherent sum at the largest band weight,
the solver recloses on finer grids. It requires successive colored
amplitude vectors to agree to 0.1% in Euclidean norm, with up to four
refinements reported in `stats.noise_refinements`. This is a numerical
screen. Independently vary the time grid and the number of bands.
The [cancellation test](../bench/pss/flicker.md) places a probe 1 Hz
from a 1 GHz drive, where one grid overestimated excess power by 335×.

In the [modulated MOS channel](../examples/pss/channel.cir), zero
drain bias leaves thermal noise even with zero DC current. At each
phase, the channel and resistor have total conductance
G = (1.5 + 0.8 sin θ) mS. Averaging 4kBT/G predicts
1.30637747542 × 10⁻¹⁷ V²/Hz. K=10 gave 1.30637747514 × 10⁻¹⁷ V²/Hz.
The separate transistor prediction averages 4kBT (G − 0.5 mS)/G².
This checks both the time-varying gain and the modulation of the
noise generator itself.

All bands share the period multiplier z = exp(j2πFT). Solve
`(zI − dΦ/dx) δx = b` for each forced response, with b the trajectory
perturbation from zero initial perturbation. Combine its two-stage
Fourier projection with those of the homogeneous columns. The step
limit accounts for the highest requested frequency. Independently
increase K and reduce maxstep to check truncation and quadrature.

## Oscillator phase noise

```sh
out/mirch pss examples/pss/phase.cir --rise x 0 --warmup 7u --phase-noise @all 1k 2
out/mirch pss tests/transient/ring.cir --rise a .9 --warmup 1n --phase-noise Ma 1Meg 8
```

Choose an offset between zero and half the solved fundamental. For a
given sideband count, the shooting grid covers the entire offset range.
Changing offset can still trigger additional noise refinement when bands
nearly cancel. The `phase_noise` object reports one-sided phase density `phase_rad2_per_hz`,
its small-phase single-sideband estimate `ssb_per_hz` (half the density)
and `ssb_dbc_per_hz` (10 log₁₀ of that estimate, null at zero).
The contributors' complex sidebands are in rad/√Hz. Square their
magnitudes and sum to recover the one-sided value. For a single selected
device these figures describe its contribution alone.

The calculation tracks **asymptotic phase**. Interpret its SSB estimate
only for small fluctuations and offsets well below the relevant bias and
amplitude relaxation rates. Even 1% of the carrier can be too high for a
slow control path. `large_phase_warning` flags offset × one-sided density
≥ 0.1 rad², a local warning that cannot replace an integrated phase budget.
Avoid extrapolation into the carrier linewidth. No cycle slips, finite
line shape, threshold-dependent AM or correlated trap dynamics are modeled.

The solver uses a [perturbation projection vector](https://jaijeet.github.io/research/PDFs/2003-TCAD-Demir-Roychowdhury.pdf).
Let M be the cycle Jacobian, v its log-period derivative column and w
a left neutral mode. A bordered transpose solve enforces wᵀv = 1,
so w measures asymptotic phase advance in cycles. Both neutral mode
residuals, weighted by orbit excursion, must be below 10⁻³. The solver
checks contraction on M − vwᵀ before reporting noise. That is the
meaning of `contracting_power` for this analysis. A growing transverse
mode blocks the result. This calculation requires ≤128 unknowns.

Reverse the accepted trajectory with terminal weight w. For each
independent input process, project its periodic modulation at k/T and
apply its spectrum at |offset + k/T|. Divide the projected cycles by T
and integrate angular frequency at the offset. The resulting complex
scale is 1/(j × offset × T). Vary K, timestep and crossing choice
independently. A numerically unresolved null may need more sidebands.

The [unit-circle oscillator](../examples/pss/phase.cir) runs at 1 MHz.
Its angular tuning gain is 10⁶ rad/s/V. At offset f in Hz, the excess
tune spectrum is 10⁻¹²/f V²/Hz. Therefore the predicted phase density
from this source is `(1e6 / (2πf))² × 1e-12/f`. At 1 kHz this gives
2.53303 × 10⁻¹¹ rad²/Hz. The independent white sources add 6.29815 × 10⁻¹³
rad²/Hz. The combined SSB estimate is −108.867 dBc/Hz. The
[regression](../tests/pss/check.py) checks the 1/f³ and 1/f² terms
separately and varies the rising threshold on a CMOS ring.

### What happens at the clock threshold?

A slow tuning node can make the asymptotic phase a poor predictor
of actual edge timing. Run the same oscillator with `--crossing-noise`
or the Python selector `crossing_noise=` to measure the phase advance
of the specified rising edge, once per cycle. Both use the `phase_noise`
object. Check that `method` is `crossing_projection`. For time error
density divide rad²/Hz by (2π/T)². This is a spectrum of sampled edges.
The small-angle SSB conversion describes the corresponding phase
modulation, without predicting the spectrum of an arbitrary waveform.

```sh
out/mirch pss tests/transient/ring.cir --rise a .9 --warmup 1n --crossing-noise @all 10Meg 16
```

The edge projection multiplies the selected voltage perturbation by
2π/(T × rising slope). Each signed band enters through the same closed
cycle response (zI − M)⁻¹. Solve a bordered transpose for the component
transverse to phase. Add the neutral term vwᵀ/(z − 1) separately so a
small error in the unity multiplier cannot move the low-offset pole.
The spectrum includes aliases only through ±K. Inspect convergence as
K increases. An algebraic path from white noise straight to the crossing
may have no finite answer without a bandwidth limit.

For a tune pole with time constant τ, the squared tuning response at
each incident frequency ν acquires a factor 1/(1 + (2πτν)²). In a
[held-out oscillator](../bench/pss/phase.md) with τ = 1 ms, the two
answers at a 1 kHz offset differed by 40.48×. An independent small
sinusoidal perturbation confirmed the attenuation. Check the chosen
node and threshold, especially near a shallow slope or an extra edge.

### Periodic compact spectra

For BSIM4 and BSIM-CMG levels 107 and 111, explicitly opt in to a
**frozen-bias approximation**. It applies to `--pnoise`, `--phase-noise` and
`--crossing-noise`. In Python add `frozen_compact_noise=True` to
`.pss(...)`. The report records `compact_assumption="frozen_bias"`.
A single named source excludes the noise of other devices while
preserving their loading.

```sh
out/mirch pss models/bsim4/inverter.cir --period 4n --probe out \
    --pnoise @all 10Meg 2 --frozen-compact-noise
python3 bench/pss/compact_noise.py --mirch out/mirch --ring --show
```

Use the [BSIM4 build](models.md) for this example. On the mixed build
add `--osdi out/models/bsimcmg.osdi` for CMG 111 or
`--cmg107 out/process/bsimcmg_107.osdi` for CMG 107 to the Python check.

The solver samples the compact noise routine at each accepted stage
and each absolute input frequency. All branches of one generator see the same
excitation. Apply their complex weights coherently, conjugating the
weights at negative input frequencies. Preserve the channel direction
of the excess generator across drain reversal. Sum powers only across
independent generators and bands. Device evaluation cost grows with K.

This assumes the same generator identity, phase convention and
instantaneous spectral factor around the orbit. A stationary model
alone cannot establish these correlations in silicon. The model omits
trap history and correlations between separate devices. An unknown
source or a DC input band blocks the result. The orbit must resolve
every reversal. A forced BSIM4 drain crossing with an ideal current
tap can still fail with `E_TIME_RESOLUTION`.

With `--frozen-compact-noise`, BSIM4 TNOIMOD=1 can add private drain
and source contacts just as in AC noise. Mirch rebuilds the circuit
locally before warmup, so the orbit and noise transfer include those
contacts. This can change the bias slightly from ordinary PSS. The
BSIM4 4.8.3 evaluator warns that TNOIMOD=1 is unsupported and may be
removed. When it substitutes 1000 S for a missing contact conductance,
the calculation includes that substitution. Check stderr and the model
card before relying on this option.

The [mixer control](../bench/pss/compact_noise.py) compares individual
bands, including BSIM4's correlated drain and gate path, to independent
AC noise sweeps at 5 and 15 GHz. The 10 GHz mixer gives equal power
weights 1/4 at signed inputs −5 and +15 GHz. The largest relative
band-power difference was 6.21 × 10⁻⁸ for BSIM4 TNOIMOD=2,
2.57 × 10⁻⁷ for TNOIMOD=1 with gate resistance, 5.13 × 10⁻⁸ for
CMG 107 and 4.89 × 10⁻¹² for CMG 111.
A [swept gate](../bench/pss/frozen.py) varies the source itself.
These checks share the compact models. On the synthetic 2.483 GHz
BSIM4 ring, K=8 and K=16 gave −77.57797 and −77.57783 dBc/Hz at 1 MHz
offset. This tests sideband convergence for one model and phase choice.

## Challenge the phase

[A 10 mΩ resonator](../examples/pss/resonance.cir) is a counterexample
to using closure as an accuracy certificate. Its loaded Q is 10,000.
At resonance the reactances cancel, so the resistor sees unit complex
gain. The default grid gave scaled closure below 10⁻⁸ and gain
0.9999914 − 0.00284885j. A magnitude check can miss this error.
The refined grid below gave 1.0000000003 − 0.00002920j.

```sh
out/mirch pss examples/pss/resonance.cir --period 62.83185307179586n \
  --probe out --pac Vdrive 15915494.309189534 0 tran.maxstep=1.9p
```

With the [compact models](models.md) enabled, run
`python3 bench/pss/compact.py --mirch out/mirch --json`.
The checked [mixed buffer](../tests/mi_device/buffer.mi) exercises
BSIM4 and BSIM-CMG together. At a 1 GHz clock, its 1 MHz carrier
response was 0.599520 − 0.000251j V/V. Offsetting both pulse levels
by ±1 mV gave a mean-output slope of 0.599530 V/V. This low-frequency
consistency check shares the device equations.

## Earlier experiments

[Case histories, failure analyses and replay commands](history/shooting.md)
