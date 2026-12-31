# Driven harmonic balance

Use `.hb` to ask for **complex steady-state conversion products** without
integrating the startup transient. The [resonator](resonator.cir) has Q = 10,000.
After 1,000 cycles its free response envelope still has 73% of its original
amplitude even though the change over one cycle is below 0.001. Two linear
systems, at DC and the fundamental, give unit resonant voltage gain and 10 kV
peak across the capacitor. The [mixer](switch.cir) needs nonlinear balance.

```text
Vrf in 0 tone(0 10m 101Meg 30)
Vlo lo 0 tone(0.45 0.4 100Meg -60)
M1 in lo out 0 nsw w=10u l=1u
.model nsw nmos (level=1 vto=0.45 kp=500u lambda=0.04)
R1 out 0 1k
C1 out 0 159.15494309189535p
.hb freq=100Meg harmonics=7 freq2=101Meg harmonics2=2
.measure if_real v(out) real k=-1 l=1
.measure if_imag v(out) imag k=-1 l=1
.measure spur v(out) mag k=3 l=-1
.end
```

* `tone(offset amplitude Hz degrees)` drives a cosine in volts or amps.
  `mix(amplitude RF_Hz RF_deg LO_Hz LO_deg gain)` drives the product of
  the RF cosine and tanh(gain × LO cosine). Zero gain selects the plain
  cosine product. The [product deck](mixer.cir) uses this built-in source.
  Independent DC sources work too. Use the two exact axis frequencies
  for `mix`. A `tone` can drive **any retained positive integer harmonic**
  of either axis. For coherent 2 and 3 MHz drives, set `.hb freq=1Meg
  harmonics=3` and use two sources. The phase argument belongs to that
  harmonic. The parsed frequency must equal the integer times the axis
  frequency exactly. Mirch rejects detuned or out-of-range drives.
* Omit both `freq2` and `harmonics2` for one tone. The signed indices
  select k × freq + l × freq2, each defaulting to zero. Return DC directly
  and other modes as **peak** phasors with exp(+jωt). Choose `real`, `imag`,
  `mag` or `phase` in degrees for a voltage, voltage difference or branch
  current. Reversing both indices conjugates the result.
* `samples` sets a minimum quadrature grid on each driven axis. FFT
  sizes round up to powers of two. Raise `harmonics` independently of
  `samples`. Keep refining orders until the requested results stabilize.
  `rtol` defaults to 1e-5. Newton targets a maximum per-coefficient
  residual and correction of 1e-4 × rtol in [local units](../../docs/history/rf.md#current-scales).
  A doubled grid may leave up to eight times these tolerances, using the
  last Jacobian to estimate the correction. This tests quadrature on the
  retained modes. Omitted modes can still affect a spur.

### Does the requested spur move with harmonic order?

Nonlinear HB with measurements repeats the solve with two more harmonics
on each driven axis. This includes the next odd mode of a symmetric clipper.
The larger solve starts from the requested orbit with zeros in the added
modes. It includes charge and flux, and recovers passive nodes and branch
currents before comparing complex peak phasors. This works even if a
large DC term would hide changes in the total current power.

A phasor shift exceeding 2% of the larger magnitude plus a numerical
floor returns `E_HB_ORDER`. The floor is max(1e−9, 8e−4 × rtol) times
1 V, 1 mA or 1 K according to the probe. This screens gross changes.
It cannot bound the error of either order. Small shifts can accumulate,
a weak spur can sit below the floor, and a real or imaginary component
can be much smaller than the whole phasor. Refine further before making
a close decision.

The auxiliary solve allows 1,024 coupled real coefficients after port
reduction. JSON `stats.hb_order_probe` reports `compared` or the error
code that prevented comparison. For example, `E_HB_COLLISION` can occur
when only the larger rectangle has coincident frequencies. In that case
the requested projection remains available and `--explain` warns that
the comparison was unavailable. An order failure in either solve rejects
the result. Counters include the cost of the additional solve.

In [the dual storage regression](order.py), the capacitor voltage in
volts and inductor current in milliamps both obey
(1 + 6x²) dx/dθ = 3 cos θ − x. Order 3 gives 129.242 − j50.582 mV
for the third harmonic of the measured voltage. Order 5 moves it to
143.629 − j52.347 mV. Using 128 phase samples still rejects order 3.
Order 63 agrees with a separate RK4 integration within 1 nV at
149.509 − j52.264 mV. A second test solves a cubic load line directly
at each pair of phases and checks a weak signed mixing product.

**Keep weak drives at a null.** With two opposed 1 A tones at ±90°
and a 1 fA in-phase tone in parallel on 1 TΩ, the voltage is 1 mV.
Direct sine and cosine evaluation had left 122 µV of false response.
Mirch now reduces each angle around the nearest exact quadrant and
compensates current summation in each Fourier coordinate. The
[check](check.py) varies the opposing phases and the order of sources.
A null between different circuit paths still depends on the accuracy
of the network solution.

## How the computation scales

Each independent phase has its own Fourier axis. Moving the RF from
101 MHz to 100.01 MHz changes the common period from 1 µs to 100 µs.
The MOS example at orders (7, 2) used **81,920 nonlinear phase samples**
for the requested solve and 237,568 including the order comparison. The number of grid points depends on the waveform.

* The linear path solves G + jωC at each retained signed frequency.
  For the ideal clipped product the LO series is computed independently
  on successive midpoint grids. The RLC and controlled linear devices
  use the simulator's ordinary stamps. The solver checks terminal currents
  independently and retains a second floating-point component for tiny
  differential voltages. A 1 pΩ link feeding 1 MΩ at 1 V needs this
  correction to recover a 1 aV drop and a 1 µA source current.
* The nonlinear path starts with the linearized response to the full
  drive at the mean-drive operating point. If this overbiases a junction
  and the solve fails, Mirch retries from the operating point with damping
  from the first step. The [damped retry](../../docs/history/rf.md#stored-charge-and-strong-drive)
  can begin immediately on an extreme prediction. Mirch compensates
  linear sums and state updates, then
  evaluates currents F, charges Q and their analytic derivatives using
  the same device implementations as transient analysis. Each output
  mode h uses F[h] + jω[h]Q[h]. A Jacobian block couples h to m through
  slope coefficients at h−m and h+m. Damped Newton can reuse a previous
  grid's factorization while the physical residual contracts. The fine
  FFT also yields both single-axis refinement tests by folding its
  Nyquist images. This cut the switch from 143,872 to 81,920 sample
  evaluations and from 12 to 3 factorizations.
* Large linear interiors can be eliminated before nonlinear iteration.
  For interior rows Cx + Dy = d, store D⁻¹d and −D⁻¹C per frequency,
  then recover y from the solved terminal voltages x. Check recovery
  against the original equations. The test splits a resistor into 2,048
  sections and probes an interior tap with an added AC current and load.
  All 154,050 real coefficients reduce to 300 for the coupled solve.
  The full and reduced answers agree to 1e-12 in volts or amps.

## Replay

For the external comparisons, follow the [reference setup](../../docs/references.md).

```sh
make
out/mirch tests/rf/switch.cir
python3 tests/rf/check.py out/mirch
refs=out/references/bin
python3 tests/rf/compare.py --xyce "$refs/Xyce-7.10.0" --ngspice "$refs/ngspice-47" \
    --repeat 5 --refine >out/rf-score.jsonl
python3 tests/rf/compare.py --xyce "$refs/Xyce-7.10.0" --ngspice "$refs/ngspice-47" \
    --repeat 3 --cases near near-switch product sweep edit >out/rf-edits.jsonl
python3 tests/rf/compare.py --xyce "$refs/Xyce-7.10.0" --ngspice "$refs/ngspice-47" \
    --rss --cases mixer switch near near-switch >out/rf-memory.jsonl
```

## Earlier experiments

[Case histories, failure analyses and replay commands](../../docs/history/rf.md)
