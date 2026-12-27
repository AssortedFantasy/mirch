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
scripted edit. Operating point, [AC](../ac/README.md),
[harmonic balance](../rf/README.md#does-a-local-spur-cancel-at-the-supply)
and transient `init=op` are supported. A nonzero bias initializes the entire line at DC.
The ideal model has neither dispersion nor attenuation in transit. Resolve
frequency-dependent losses separately. Explicit line initial conditions
and direct `i(T1)` probes are unsupported.

For a static linear termination network, the [all-history eye
experiment](../../lab/channel/network.md) reads a circuit through
`inspect`, bounds reflections over arbitrary words and emits the
worst witnesses as native transient decks.

## Bias-dependent loads

Operating point and AC support [time-invariant compiled laws](../../docs/physics-ir.md).
For example, the [line check](check.py) holds a saturating coil at 1 mA
through a 1 ns line. Its 1 µH zero-bias inductance falls to 0.420 µH at
this bias. With a 1 V ideal AC drive, load impedance Z and flight phase
θ, the winding current is `1 / (Z cos θ + j Z0 sin θ)`. The check covers
quarter, half and full turns, both in a fresh process and with reused
bias derivatives. Compiled laws still require a circuit without delayed
lines for transient analysis.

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
  Fine `maxstep` requests subdivide straight segments. A matched one-shot
  line needs only five intervals for a one-second observation with a 1 ns
  flight and no requested maximum step.
* **line-sdirk2** handles storage and nonlinear devices. Use `--generic`
  to request this path explicitly. Only accepted points extend the incoming
  PWL histories. Their known future corners constrain the adaptive solver
  so neither stage extrapolates delayed data. Check convergence by tightening
  tolerances and `maxstep`, especially over repeated reflections.
  A local current can change instantly at a ramp corner. The meter checks
  both limits when known and flags unresolved samples and crossings.
  A port voltage discontinuity that would propagate within the simulation
  stops with `E_LINE` because the delayed history needs a single launch
  voltage per timestamp. See [the matched line and buffer checks](check.py).
* **line-periodic** answers measurements on the grounded source, series
  resistor, line and resistive load topology above with one PULSE source.
  A matched load admits an arbitrary flight time. For mismatched loads the
  period must equal 1 through 64 full round trips with the active pulse
  fitting in one round trip. The solver requires representable pulse
  phases, a per-period echo multiplier of magnitude at most 0.99999 and
  probes that do not mix near and far phases.
* **line-bounded** approximates arbitrarily phased pulse returns by a
  [bounded series](#off-grid-returns). This path requires at least 128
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
