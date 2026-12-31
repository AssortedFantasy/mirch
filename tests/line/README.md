# Transmission lines in Mirch

Use a four-terminal lossless T card. Both pairs are differential ports in
positive, negative order. `z0` is the characteristic impedance in ohms.
`td` is one flight time in seconds. Both are required and strictly positive.
Use a zero-volt series source to sense a port current.

```text
Vdrive d 0 pwl(0 0 0.5n 0 0.6n 1)
Rs d a 50
T1 a 0 b 0 z0=50 td=1n
Rl b 0 100
.tran to=4n
.measure far v(b) at=2n
.measure edge v(b) rise=1 level=0.3333333333333333
.measure draw i(Vdrive) at=3n
```

Expect 2/3 V, 1.55 ns and −1/150 A. Use `T1.z0=75` or `T1.td=830p` for a
scripted edit. Operating point, [DC sweeps](../../docs/native.md#dc-source-sweeps), [AC](../ac/README.md),
[harmonic balance](../../docs/history/rf.md#does-a-local-spur-cancel-at-the-supply)
and transient `init=op` are supported. A nonzero bias initializes the entire line at DC.
At DC the port voltages agree and the currents into the two ports sum to zero.
The ideal model has neither dispersion nor attenuation in transit. Resolve
frequency-dependent losses separately. Explicit line initial conditions
and direct `i(T1)` probes are unsupported.

For a static linear termination network, the [all-history eye
experiment](../../lab/channel/network.md) reads a circuit through
`inspect`, bounds reflections over arbitrary words and emits the
worst witnesses as native transient decks.

Window and event measurements use the same sampled meter on the
piecewise-linear path. Adding an average of a voltage source current
to a resistively terminated cascade preserves its reflection events.
Use `--generic` to compare with the SDIRK2 propagation path.

## Transient sensitivities

For fixed samples and integrals of voltages or solved branch currents,
`mirch sensitivity --json` reports partial derivatives for the resistors,
line impedances and flight times. Use `--wrt T1.td` for one field. This
requires the `line-pwl` solver with `method=auto`, operating-point startup,
R/E/G terminations and DC, PWL or PULSE drives. Dynamic terminations
and measurements that select events require a different derivative.

The JSON field `derivative_scope.method` is `centered_line`. Each field
costs four additional forward solves. The initial relative offsets are
±1/16384 and ±1/32768. Delay offsets shrink to keep even repeated
flights within a quarter of the nearest distinct waveform interval at
a sample or integration boundary. The shortest launch ramp also limits
the step. This matters for a 4 ps bipolar pulse arriving after 100 ns.
Both original offsets would step over its zero crossing and incorrectly
report a flat response. The [regression](check.py) checks the 5 × 10¹¹ V/s
slope there and a second arrival after three flights. Every solve
reconstructs its own arrival times and reflections.
Mirch compares the two centered slopes and the one-sided slopes, then
uses Richardson extrapolation. A strobe exactly on an arriving corner
can have different left and right delay derivatives. Such an observation
gets `inconsistent_parameter_slopes` and no gradient. Other observations
remain available. The check is empirical. Finite offsets can miss short
features. Confirm the result with the actual circuit edit.

In the [line test](check.py), a 50 Ω source feeds a 100 Ω receiver through
a 50 Ω line. After one flight and before the next echo, a 1 V step gives
`2 Z Rl / ((Rs + Z)(Rl + Z))`, or 2/3 V. Its derivative with respect to
Z is 1/450 V/Ω. The matched source absorbs the reflection. Changing Z
also changes the source match, so after three flights the derivative
from the new echo cancels the first arrival's impedance derivative.

## Bias-dependent loads

Operating point and AC support [time-invariant compiled laws](../../docs/physics-ir.md).
For example, the [line check](check.py) holds a saturating coil at 1 mA
through a 1 ns line. Its 1 µH zero-bias inductance falls to 0.420 µH at
this bias. With a 1 V ideal AC drive, load impedance Z and flight phase
θ, the winding current is `1 / (Z cos θ + j Z0 sin θ)`. The check covers
quarter, half and full turns, both in a fresh process and with reused
bias derivatives.

Delayed transients use the same compiled current and charge equations
as the ordinary SDIRK2 solver. Junction diodes with series resistance,
depletion charge, transit time or breakdown, JFETs, and continuous
behavioral sources can terminate a line. This includes networks of
several lines such as a [split RLGC channel](../../docs/ports.md).
A sinusoidal voltage or current drive, including phase, onset delay and
damping, uses the same anti-aliasing and error controls as other SDIRK2
circuits. The initial line voltage and current follow the SIN value at zero.
The [smooth history check](check.py) compares a 2 GHz damped tone against
a sum of delayed replicas with a negative round-trip gain. It also checks
a matched 50 Ω source driving a 1 to 2 pF moving capacitor. During the
ramp, `d(Cv)/dt = (1 − v)/50`. The load voltage falls despite the constant
drive and the source sees the change one flight later. Integrating the
source current recovers the extra 1 pC of stored charge.

### Switching a termination

A finite-resistance [S or W switch](../../docs/native.md) or an explicit
behavioral comparison can launch a voltage step. Try this switched load.

```text
Vdd d 0 1
Rs d a 50
T1 a 0 b 0 z0=50 td=1n
Vg g 0 pwl(0 0 1n 1 2n 0)
S1 b 0 g 0 contact
.model contact sw(ron=50 roff=150 vt=.5)
.tran to=3n
.measure ret v(a) fall=1 level=.625
.measure work p(S1) integral
.measure heat p(Rs) integral
```

At 0.5 ns the load changes from 150 to 50 Ω. Its voltage drops from
750 to 500 mV. The change reaches the source at 1.5 ns. The switch
dissipates 12.5 pJ and the source resistor 7.5 pJ. Their sum equals
the work supplied over the complete excursion, since the line returns
to its initial state. The [checks](check.py) repeat this experiment
with a current-controlled switch and a behavioral load, then drive a
second line from a comparator that reads the first line's echoes.

Adding the delay can make two adjacent launch times round to the same
arrival time. A repeated sample of a step's final value is harmless.
If two distinct jumps would merge, the solver reports
`E_TIME_RESOLUTION` to avoid silently deleting a pulse.

Use a comparison such as `IF(V(a)>.5,1,0)`. A raw truth test such as
`IF(V(a),1,0)` lacks a crossing surface and gives `E_ANALYSIS`.
A continuous clip such as `LIMIT(V(a),0,1)` can change slope without
launching a jump. Simultaneous changes to a switch and a moving
storage law, and unresolved jumps in port voltage, remain unsupported.

The [charged clamp test](check.py) sends a 50 ps, 2 V ramp down a
200 ps line with a matched 50 Ω source. The far junction sees that
delayed ramp through 51 Ω including its 1 Ω series resistance. The test
independently integrates the scalar equation
`(Cj + TT dI/dV) dV/dt = (Vdrive − V)/51 − I` and checks the terminal
voltage after adding the series drop. One more flight later the near
end sees the returning wave, equal to the far voltage less half of the
delayed ramp, superimposed on the present launch. On the five sample
pairs, maximum error fell from 294 µV at `rtol=1e-3`, `atol=1e-6` and
`maxstep=50p` to 0.29 µV at `1e-6`, `1e-9` and `5p` respectively.
The independent integration changed by less than 0.1 nV when its step
halved from 125 fs. This tests numerical propagation for the specified
model. It does not validate a physical clamp against hardware.

An [integral](../../docs/native.md) can drive a line or depend on its
delayed voltage. For example, `B1 b 0 I={idt(v(b)/50n)}` is a 50 nH
inductor with zero initial current. The [line tests](check.py) compare
its response to the analytical exponential, delay a chirped oscillator
and check a receiver gated by a second clock. A gated integrand can
change when the wave arrives without resetting the accumulated state.
`ddt` on a delayed network remains unsupported. A voltage jump can
require an impulse and a directly sensed known rate needs a distinct
one-sided slope projection.

**Give a time-dependent behavioral source an explicit time scale.**
An adaptive step can miss an entire pulse between samples. In the
[line check](check.py), a matched load should reproduce
`Bsrc a 0 V={exp(-((time-.6n)/.05n)*((time-.6n)/.05n))}`
one nanosecond later. With a 2 ns stop, the default grid missed both
1 V peaks and reported 9.62 × 10⁻²⁹ V. With `maxstep=20p` the samples
at 0.6 and 1.6 ns both reached 0.9999974 V. A measurement time does
not force an integration step. Refine `maxstep` below the fastest
feature and check convergence as for other
[behavioral sources](../../docs/devices.md#behavioral-sources).

## How the transient works

At each port, call the differential voltage v, current into the line i, and
impedance Z. The quantity `a = v − Zi` arrives from the other end. A Norton
source a/Z in parallel with Z presents this termination to the local circuit.
The outgoing quantity `2v − a` arrives at the opposite end one flight later.
At DC both voltages agree and currents sum to zero. An extra branch per line
enforces these conditions, including the nonlinear bias solve.

* **line-pwl** solves for voltages and right derivatives at corners using
  one fixed conductance matrix after DC. Only outgoing slope changes enter
  the event queue. The existing meter integrates and interpolates the
  resulting straight segments. Multiple sections, open stubs, PWL and
  PULSE excitation, current sources, R, E and G devices are supported.
  A [matched splice](../../bench/line/README.md#spliced-lossless-lines)
  passes the opposite incoming wave exactly. A real impedance step
  or a third branch still uses the network equations.
  Fine `maxstep` requests subdivide straight segments. A matched one-shot
  line needs only five intervals for a one-second observation with a 1 ns
  flight and no requested maximum step.
* **line-sdirk2** handles SIN, moving storage and nonlinear devices. Use `--generic`
  to request this path explicitly. Only accepted points extend the incoming
  PWL histories. Their known future corners constrain the adaptive solver
  so neither stage extrapolates delayed data. Check convergence by tightening
  tolerances and `maxstep`, especially over repeated reflections.
  A local current can change instantly at a ramp corner. The meter checks
  both limits when known and flags unresolved samples and crossings.
  For a switch or latched comparison, the history stores each resolved
  outgoing jump as a pair of one-sided limits. The integrator first
  reaches the arriving limit, then applies all wavefronts at that time
  together and holds stored charge and flux through the projection.
  A jump consumes zero time. A clamped terminal can still reflect it.
  Unresolved changes and an instantaneous voltage jump in an ordinary
  circuit without latched events give `E_LINE`. See [the checks](check.py).
* **line-matched** uses SDIRK2 with a known delayed drive when the only
  line has a grounded ideal voltage source through exactly Z and a
  compiled load without explicit time terms. Source-side KCL gives
  `2v − a = Vdrive` for every incoming wave. If no probe or downstream
  control reads the near voltage or source current, the return cannot
  affect any requested result. The receiver gets the source corners
  delayed by one flight. Nonlinear loads or storage require
  `maxstep <= td` for this shortcut. Only an affine network without
  storage can lift the flight-time cap. Otherwise a single step could
  miss a narrow response to a voltage ramp, as in the 10 ps line
  [regression](check.py). A trace, `--generic`, a mismatch, a tap at the
  near node or more than 4096 delayed launch knots restores ordinary
  propagation. In the [one-billion-flight check](check.py) a 1 ps line
  driving a 100 Ω behavioral load reaches 1 ms in 23 steps, with a
  1/3 V crossing at 551 ps. Streaming both histories exhausted the
  64-step budget at 64 ps. Both methods are checked against the same
  charged-clamp calculation above.

  With explicit `tran.method=sdirk2`, a grounded resistor R at the far
  end of an otherwise isolated linear link also gives the exact return.
  Delay the launch by two flights and multiply by (R − Z)/(R + Z).
  The matched source absorbs that return. Both ends and source current
  remain observable, even in a trace. The Yocto 34 pulse through a
  10 fs link took 111 steps to 10 ns with a 100 ps cap. On `9b484b9`
  a million steps reached only 9.50 ns. The [line test](check.py)
  checks positive and negative echoes and stops partway through a ramp.
* **line-periodic** answers measurements on the grounded source, series
  resistor, line and resistive load topology above with one PULSE source.
  The line may have multiple equal-impedance, ground-referenced sections.
  A matched load admits an arbitrary flight time. For mismatched loads the
  period must equal 1 through 64 full round trips with the active pulse
  fitting in one round trip. The solver requires representable pulse
  phases, a per-period echo multiplier of magnitude at most 0.99999 and
  probes that do not mix near and far phases.
* **line-bounded** approximates arbitrarily phased pulse returns by a
  [bounded series](#off-grid-returns). This includes mixed-phase
  differences and [interior taps](../../bench/line/README.md#inside-a-cable-after-a-billion-cycles)
  on an unbranched equal-impedance line. It requires at least 128
  periods and sufficient damping. If neither pulse method qualifies,
  ordinary propagation takes over. `--trace` requests ordinary propagation.
  Both pulse methods spend zero transient steps. The requested crossing
  number can therefore exceed `maxsteps`.

The line has potentially unbounded memory. Numerous distinct reflection
paths or a tiny flight time in the adaptive solver can exhaust `maxsteps`.
Ordinary propagation has no amplitude cutoff. Delayed corners can coincide at binary64 time
resolution. The solver rejects unresolved voltage changes. The PWL path
also tolerates a shift of up to two time ulps across an incoming slope if
its effect is within one percent of `atol`. A near-tangent threshold or a
change near machine roundoff merits a replay with a wider edge or rescaled
circuit. An ideal DC loop can have indeterminate currents and fail startup.

Two matched lines can expose a spurious edge. The
[simultaneous arrival check](check.py) drives both from one NMOS drain.
With 410 and 350 ps delays the integral of the receiver difference is
the initial-to-final drain drop times 60 ps, or 17.8571364 V·ps.
At `cd4f29f` the run failed with `E_TIME_RESOLUTION`. The preceding
nonlinear solve could leave a correction larger than the actual change
across two nearly simultaneous launches. When carrying a propagation
history, nonlinear SDIRK now takes one additional Newton correction at
either endpoint of a forced interval that could round to one timestamp. It still checks for a real collapsed
transition. This does not reduce the number of propagated corners.

With 410.792 and 351.781 ps delays the same driver exposes a second
cost. Two successive arrivals can be one floating-point tick apart.
Growing a new time step from that tick adds many points. Each of these
points can create several more delayed corners. Keep the incoming knots
and retry the unclipped proposal after an accepted history corner.
The next breakpoint, maximum step, error and residual checks still apply.

On the second pair in `python3 tests/line/check.py out/mirch`, the change
reduced accepted steps from 48,036 to 8,803. Both runs gave
24.94993618 V·ps against the analytic 24.94993618 V·ps. The baseline
was `a826527` plus `2a04353`. Delays with many distinct sums can still
exhaust the step budget.

On a continuous line, each in-flight knot also carries the rounding
remainder of its arrival time. The solver uses binary64 timestamps,
then includes the remainder in the next delay sum. This keeps a split
line from accumulating one extra rounding error at each bounce. When
several arrivals share a tick, the earliest supplies the remainder.
An explicit source corner takes precedence. Switched fronts still use
their two-sided event calendar.

A knot on one line also samples unrelated lines at the accepted
binary64 time. Carrying its remainder can shift those samples by a
tick. Use the accepted time plus TD if that shift would change the
arriving straight segment by more than 1% of `atol` or occupy the next
source corner's time. If the shifted samples collide, first try the
two distinct times available from the accepted launches. Moving an
earlier knot requires a segment entirely in the future, with all
previous interpolation limits still satisfied. The [16-tick ramp
test](check.py) isolates this case with two unrelated delayed drives.
At `62f2e01` one choice of delays produced 0.6875 V at the receiver
where a matched termination requires 0.625 V.

A later flight can map two distinct samples of a continuous ramp to one
receiving time. With no pending front, Mirch keeps the first value for
launches within 4ε of the launch time if the difference is within both
1% of `atol` and 4096ε on the voltage scale (at least 1 V). This can
include one source corner in a continuous network. Two source corners
still require agreement to arithmetic roundoff. Here ε is binary64
machine epsilon. This limits the additional allowance for solver noise
even with loose tolerances.
The [coincident sampling test](check.py) checks the midpoint and area
of a 2 ps matched ramp. Turning the samples into an explicit 0.5 pV step
still yields `E_TIME_RESOLUTION`.

The [repeated-flight check](check.py) compares a capacitive
termination against the plateau sum and a 0.3 + 0.7 ns splice against
its steady 4/7 V forward and 2/7 V return pulses. On `d643c49`, the
first stopped at a spurious collision and the second used a million
generic steps by 98.9 ns. With the remainder, the generic solve
reached 300 ns in 246,479 steps. Incommensurate delays can still
produce many distinct knots.

Adding 1 fF across the 150 Ω load changes the peak. Write
τ = (50 Ω ∥ 150 Ω) C. When a pulse period equals one round trip, the
steady forward wave has transfer function
`(4/7)(1+sτ)/(1+4sτ/7)`. This follows by summing the load reflection
`(1/2−sτ)/(1+sτ)` multiplied by −1/3 at the source. Forward and
return pulses reach the tap separately. The forward peak at the end
of the 100 ps rise is 0.571520408163 V. At `62f2e01` the solve stopped
on a collision at 290.2 ns. The corrected run took 330,235 steps and
gave 0.571520408165 V. The full-history check with `--generic`
needed 1,159,909 steps, above the default million-step budget.

### A dispersive line with storage

The [eight-cell skin-effect case](echo_oracle.py) puts eight parallel
R–L pairs in series per cell. On `d643c49` one forced interval of
2.07 × 10⁻²⁵ s failed the backward-error test at 1.496 ns. Run
`python3 tests/line/check.py out/mirch` to exercise the full circuit
and a two-cell reduction. With compensated flight times the full case
took 120,406 steps at `rtol=1e-6`. It gave 0 V at 540 ps, before the
earliest arrival at 550 ps, and 0.917659645 V at 1.5 ns.

An independent check cascades the cell's ABCD matrix in the Laplace
domain and inverts the ramp response. At 1.5 ns the result changed by
24 nV, to 0.917659806 V, when the harmonic cutoff doubled. This is a
numerical cross-check of the specified circuit. It gives no guarantee
about the fit of those skin branches to a physical cable.

A low step budget can still stop the two-cell case. The first inductor
sees a 4.20 ps time constant. Its early current has appreciable curvature
even when the measured far end stays at zero. At 5,000 accepted steps
the solver had reached 145.8 ps, with the second inductor current
controlling the last 64 steps. With the standard budget the solve took
17,811 steps and gave 0.491188328 V at 200 ps. The analytic ramp
response before the first cavity return is 0.491188274 V.

### Fewer launches with bounded interpolation error

A short step to follow one device also samples every line. Each
additional history knot can force a new step one flight later, even when
the line voltage barely moves. For a strictly monotone run of outgoing
wave samples Mirch tries to store just the endpoints. With a fixed
starting point, each intervening sample constrains the permitted slope.
Keep the intersection of **all** those intervals as the run grows. The
candidate must reproduce each removed knot within
`0.1 × (atol + rtol × |v + Zi|)` in volts. Both waveforms are piecewise
linear, so the worst absolute interpolation difference occurs at a knot.

For a grounded junction shared by at least three distinct lines, each
arriving corner can force another step on every branch. Without latched
switching, the factor above is 0.4 in both directions on the incident
lines. This trades some local accuracy for fewer forced steps. The
[star check](check.py) compares both settings (automatic and full history)
against an RC launch and its filtered −1/3 reflection.

On gauntlet case 17 (BSIM4 driving four unequal stubs), revision
`fb42859` exhausted a million steps at 5.097 ns. With
`tran.maxsteps=2000000` it took 1,489,172 steps to 6 ns and gave
−90.525896 mV at end0. The larger interpolation allowance gave
−90.526029 mV in 883,641 steps. Comparing both traces at the union
of their sample times, the largest differences were 0.753 µV at end0
and 4.18 µV at the hub. This compares two approximations. The full
BSIM4 star has no analytic reference here.

The integrator cannot change a segment once it has reached the start
of that segment. Launches retain source corners, wavefronts and resolved
extrema. A numerical reversal can force many new steps on a stub.
A turn with one side within 128ε on the local voltage scale can be
removed only if the replacement chord also reproduces it within that
roundoff window. Every later extension still checks the window. For a
plateau boundary one interval must additionally be within 4ε of the
arrival time. The [check](check.py) includes
a 3 nV reversal riding on 1 V. A 900-flight ramp with an 80 pF
source capacitor took 7,957 steps versus 133,331 with full history.
Both runs reproduced the initial RC response within 1 µV and integrated
the output to within 5 V·ps of the DC prediction of 4.02 V·µs.

The local interpolation bound does not bound global feedback error
or shifts in a nearly tangent crossing. `stats.dispatch` reports when
interpolation shortened a history. Use `--generic` to retain all varying
knots and tighten tolerances to check propagation through a particular
receiver. A trace preserves returning waves and records each accepted
sample. It can use the same bounded interpolation as a measurement run.
Combine `--trace` with `--generic` for full incoming wave histories.

## Counting distant echoes

Let q be the product of the source and load voltage reflection coefficients,
each `(R − Z)/(R + Z)`. With M round trips per pulse period, split arrivals
into M groups by their round-trip index modulo M. Each group contributes a
train of disjoint trapezoids. Each additional period contributes another
reflection scaled by q raised to M. The kth amplitude, starting at zero, is

```text
A(k) = A(infinity) + (A(0) − A(infinity)) (q^M)^k
```

Both parity subsequences are monotone. Intersect each with the threshold
test by binary search. Rank the resulting crossing intervals to find the
requested edge. At exact equality to the asymptote, preserve the sign of
the remaining tail even beyond floating-point underflow. Extrema only
need endpoints of each parity. Integrals sum a geometric series and clip
the pulse at each window boundary.

In [billion.cir](billion.cir) both 150 Ω ends have reflection +1/2.
The kth far amplitude is `(1 − 4^−(k+1))/2` V. The billionth 0.25 V rise
lands at 1.99999999955 s. The peak rounds to 0.5 V even though **no finite
pulse reaches 0.5 V**. Switching the source resistance to 10 Ω reverses the
echo sign and only alternate peaks reach the new limiting level.

```sh
out/mirch tests/line/billion.cir
python3 tests/line/check.py out/mirch
python3 bench/line/scale.py out/mirch
python3 bench/line/check.py --output out/lines.jsonl
```

The local check covers analytical echoes, the
[bit-history example](../../lab/channel/README.md), independent return
potentials, clipped windows, delayed waveform rejection, receiver capacitance
and a diode clamp. The [external comparison](../../bench/line/README.md)
runs nine fixtures in Mirch, ngspice and Xyce.

## Off-grid returns

Try `out/mirch tests/line/billion.cir T1.td=873p`. The 1746 ps round
trip shifts returns through the 2000 ps pulse period. Both ends have
reflection +1/2. The far response is the sum of unit pulse trains starting
at 1373 ps + k × 1746 ps with amplitudes `0.375 × (1/4)^k` V. More
generally, near and far echoes form two such trains with multiplier q.
A source or near probe can also have a direct contribution.

Bound the sum of absolute omitted amplitudes by the first omitted
magnitudes divided by `1 − |q|`. Stop when this bound B is at most
one millionth of the probe's absolute allowance and at most 1e−17 of
its worst absolute scale (DC bias, direct contribution and geometric
series). If that would take more than 96 round trips or the delay is
too large for phase reduction, fall back. The truncation error of a
point or extremum is at most B. That of an integral is at most B times
the window length. These bounds cover omitted physics in exact arithmetic.
Input quantization and floating-point roundoff are separate.

Between consecutive first arrivals the retained sum is periodic. Solve
one period at the merged corners. If both ends of a segment clear a
threshold on the same side by more than B plus a rounding margin, the
omitted terms cannot reverse that decision. On opposite sides, also
require the segment slope magnitude to exceed `B/min(rise,fall)`. This
guarantees a unique crossing and bounds its timing shift by B divided
by that slope magnitude. Require a shift below 1e−12 of a period and
a separate margin for roundoff. Count each whole period in bulk and
clip partial periods at the window boundaries. If a corner or threshold
is ambiguous, replay the ordinary propagation path. Demanding the
near-asymptotic 0.5 V crossing at 1.000000001 ns flight time is one case
where the 16-step limit still stops the solve.

The [independent check](echo_oracle.py) sums 100 terms directly for the
873 ps fixture. The omitted tail there is at most `0.5 × 4^−100` V. It
uses exact rational representations of binary64 times for a sample on
a steep edge. Over a billion periods, treating the parsed times as exact
decimal picoseconds changed that sample by about 132 nV.
