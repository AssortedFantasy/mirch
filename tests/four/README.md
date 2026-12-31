# Project the last period without resampling

```sh
python3 tools/test.py four
out/mirch run tests/four/drive.cir
```

The [drive](drive.cir) stacks two independent voltage sources on 100 Ω.
The 1 kHz tone starts at 30° and the 2 kHz tone at 90°. At 1.25 ms they
are at 120° and −90°. Source current has the opposite sign from load
current. On this deck Mirch gave 5.00000027% THD against 5% analytically.
For a separate comparison, `ngspice -b tests/four/drive.cir` gave 4.99994%
with ngspice 47 and its default 200-point interpolation.

The stronger test is a 200 ns triangular pulse in a 1 ms window. All
200 equally spaced points miss the pulse. Its signed mean is 100 µV and
the peak amplitudes follow a squared sinc. The [checks](check.py) also
cover a half-wave rectifier, an RC pole at half the input frequency,
a null fundamental, stream edits and short recording windows.

## What the calculation can resolve

[Native `.four`](../../docs/measure.md#harmonics-and-distortion) uses the
sampled transient solver. During the last period it caps the step at
1/64 of the highest harmonic's cycle. It integrates groups of up to
three accepted intervals with four-point Gauss–Legendre quadrature
on an interpolant of degree at most three. Source breakpoints and
zero-duration jumps split the groups. Very unequal spacing and abrupt
curvature changes use separate linear segments. Only four samples and
one compensated complex sum per bin need to be retained for each probe.

A 2 kHz input to a settled linear RC cannot produce a 1 kHz tone. Even
a 160 nV numerical residual in that bin would imply hundreds of millions
of percent distortion. The phase and normalization screen uses the
greater of a floating-point floor and a scale combining relative solver
tolerance with a comparison of interpolation degrees. The tolerance
term uses the smaller distance from the mean to either sampled extreme,
so a narrow pulse's peak or a large DC offset alone cannot dominate it.
The interpolation term compares contributions from the last two degrees
when a quadratic or cubic is available.

This is a warning threshold. The solver can still miss a fast feature
between accepted times, particularly one without a source breakpoint.
A reported magnitude below the floor still enters THD. Check convergence
by tightening the time step and tolerances for a weak-distortion claim.

## Optional RC accuracy sweep

The [sweep](sweep.py) draws three-tone series drives, RC poles and stop
phases with seed 321771. It predicts both output voltage and signed source
current. Each sine phasor sees `1 / (1 + jωRC)` at the capacitor. The
difference between initial drive and steady response adds an exponential,
projected analytically onto every bin. This matters even in a linear circuit
when the last period contains startup.

```sh
for startup in 0 20; do
  python3 tests/four/sweep.py out/mirch --count 240 --startup "$startup"
  python3 tests/four/sweep.py out/mirch --count 240 --startup "$startup" --steps-per-cycle 1024
done
python3 tests/four/sweep.py out/mirch --startup 0 --case 19 | out/mirch run - tran.method=trap
```

On revision `82a51ab` all 2,880 measurements per grid returned THD.
These are the largest absolute errors in **percentage points** across
both startup settings. The refined grid limits the entire transient to
steps no longer than 1/1024 of a fundamental cycle.

| Method | Default step limits | Refined |
| --- | ---: | ---: |
| BDF | 0.00009854 | 0.00000101 |
| SDIRK2 | 0.00037606 | 0.00027934 |
| Trapezoidal | 0.0244414 | 0.00086881 |

In case 19 with zero extra time constants, the exact finite-window result
for `v(x)` is 153.341939%. Trapezoidal integration gave 153.366381% and
then 153.342808%. A numerically converged projection here still includes
the natural response. It would be misleading to attribute it to nonlinear
distortion. These checks cover linear single-pole circuits.
