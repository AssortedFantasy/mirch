# Which receiver saw the largest glitch?

On the public GCD extraction a **150 mV limit** looks fine if you check
the first receiver, even after finding its worst launch schedule.
Checking all receivers with one simultaneous launch also passes.
Combining the two searches changes the decision.

| Net | Pins | First pin, free skew | All pins, simultaneous | All pins, free skew | Worst pin |
|---|---:|---:|---:|---:|---|
| `_116_` | 27 | 131.573 mV | 138.944 mV | **174.198 mV** | `_376_:A2` |
| `req_rdy` | 24 | 137.530 mV | 184.854 mV | **222.478 mV** | `_343_:A` |

These are model results with synthetic 500 Ω drivers, 3 fF loads and
1 V launches. Each direct neighbor can move independently by 0 to 150 ps.
An actual receiver may reject a short excursion. Use its transistor model
to decide whether it switches.

## Repeat the measurement

[Download the GCD SPEF](window.md#replay-a-legal-schedule) and build
Mirch. These scripts use the standard library. Add `--dense` to the
second command for an independent SciPy check on every pin.

```sh
python3 bench/spef/window.py out/spef/gcd.spef.gz _116_ --all-pins --jobs 4 \
  --save out/all-pins --trap
python3 bench/spef/snapshot.py out/spef/gcd.spef.gz out/all-pins/schedule.json \
  --limit-v .15 --csv out/pins.csv --save out/observe.cir
out/mirch run out/observe.cir --extract --json
```

[The search](window.py) maximizes over time and driver delays at each
receiver. The largest individual lower and upper bounds enclose the
maximum over all receivers. `possible_winners` includes every receiver
whose upper bound reaches the best lower bound. `receivers.json` keeps
their separate schedules. `schedule.json` contains the best witness.
Use one schedule at a time. Two reported worst cases need not coexist.

At the `_116_` witness, 116.519 ps into the experiment, `_376_:A2` reaches
174.19823 mV. Replaying the rounded schedule by trapezoidal integration
took 22,749 steps and differed by 47.6 nV. [The snapshot](snapshot.py)
reads **all 646 receivers** at that same instant. It also distinguishes
quiet pins from those on actively driven nets. Use `--at-ps` to look
earlier or later. A single snapshot cannot bound a peak between samples.

## Where did the charge go?

A high receiver voltage alone cannot tell us which coupling matters.
Use the same witness to measure current in the original SPEF direction
and to sum the charge delivered to a net. Both options work without
SciPy. Add `--dense` to check every wire and the rate of energy storage.

```sh
python3 bench/spef/snapshot.py out/spef/gcd.spef.gz out/all-pins/schedule.json \
  --limit-v .15 --charge-net _116_ --wires-csv out/segments.csv > out/balance.json
```

For net `_116_` at the witness, 72 neighbors delivered **23.448 fC**.
The quiet driver drained 6.373 fC. Grounded wire capacitance held
6.442 fC and receiver loads held 10.633 fC. Net `_153_` alone delivered
2.761 fC through 13 couplings. At 51 ps, 64 neighbors had taken charge
*out* of the victim. Repeat with `--at-ps 51` to see the reversal.

Every node starts at zero in this experiment. For a coupling between
the victim at $v_i$ and a neighbor at $v_j$, the charge delivered
into the victim by time $t$ is $C(v_j(t)-v_i(t))$. Count each physical
pair once. Both plates of a capacitor inside the victim cancel. Sum
these transfers and independently integrate the signed series driver
current on a continuous trajectory. Their sum must match the charge on
the grounded wire and receiver capacitors. This accounting describes
one realized schedule. Removing a capacitor would change the solution.

`--wires-csv` ties signed current and $I^2R$ loss to each positive
resistor by net, source line, record index and original endpoints.
An ideal short has no resistive loss. Across the whole GCD circuit,
15.918 mW supplied at that instant splits into 3.838 mW of driver
loss, 0.421 mW of wire loss and 11.659 mW going into storage.
`--dense` checks the last quantity against $v^T C v'$ from an independent
modal derivative. These are instantaneous powers in the synthetic
experiment. Reliability limits require additional process and geometry data.

## How the shared calculation works

For many staggered launches and many observations at a few common
times, asking for the entire state can cost less than computing a
separate waveform at each pin. Mirch uses `rc-snapshot` for eligible
`at=` requests. It works in resistor-drop coordinates, where the
conductance is the identity and the capacitance matrix $M$ is symmetric
positive semidefinite. No inverse capacitance is required.

For a ramp of width $w$ that ended $a$ seconds ago the lag behind
the instantaneous DC solution, per unit of drive increment, is

$$
K(m)=e^{-a/m}\frac{1-e^{-w/m}}{w/m}.
$$

Here $m$ is an eigenvalue of $M$. A zero mode has zero lag. Clip a
ramp still in progress at the requested time. Moving capacitor plates
use the [same checked lift](../../src/extraction/rc_plates.hpp) as
reciprocal projection.

Start each band at the youngest remaining age and include whole
intervals up to 16 times that age. Choose $s$ so the normalized ages
lie in $[4,64]$. Interpolate in $x=(m-s)/(m+s)$ at 96 Chebyshev zeros.
An old short ramp uses the average of $e^{-t/m}$ over its duration.
Use `expm1` with the original width, since even a nonzero ramp can
have identical rounded ages. If $w\ge a$,
use the integrals from zero to $a+w$ and to $a$. The sum of absolute
endpoint multipliers relative to the ramp increment is at most three.

Combine the scalar interpolation coefficients across drives **before**
applying the matrix function. One Clenshaw recurrence per band gives
every node. Each application of $X=I-2(I+M/s)^{-1}$ uses the same sparse
factor of $G+C/s$ for that band. The source and receiver counts do
not multiply the number of factorizations.

The sparse factor and triangular solves normally use binary64, even
when the rest of the calculation uses wider arithmetic. Compute
$r=(I+M/s)y-b$ from the original circuit. A large residual gets a
correction with the same factor. A difficult shift can use a wider
factor where available. The residual of the **actual** candidate
bounds the state error because the smallest eigenvalue of $I+M/s$
is at least one. The refinement trigger never decides acceptance.

### Bounding a missed mode

Write $u=t/s$, $P_u(x)=m(1-e^{-t/m})/s$. To bound the Chebyshev
tail let $x=(z+z^{-1})/2$ and $p=(z-1)/(z+1)$. Then
$P_u=(e^{up^2}-1)/p^2$. For positive Fourier orders $k$ the transformed
Cauchy kernel is $2(1-p)^{k-1}/(1+p)^{k+1}$. Move the imaginary axis to
$p=d+iy$ with $d=0.8$. The horizontal ends vanish. The rational part
$-1/p^2$ now integrates to zero by closing to the right.

Summing absolute kernels from order $N=96$ gives at most
$\rho^{N-1}/d$, where $\rho=|(1-p)/(1+p)|$.
Use $\log\rho\le-2d/(1+d^2+y^2)$. The arithmetic-geometric mean
inequality bounds the exponent of the remaining integrand by

$$
E_\eta=u[d^2+(1-\eta)(1+d^2)]-
2\sqrt{2ud(N-1)(1-\eta)}-\eta u y^2.
$$

The largest constant term occurs at one of the two endpoints of
$4\le u\le64$ by convexity. Integrating $1/|p|^2$, including both
Fourier directions and interpolation aliasing, bounds the error for
$P_u$ by $2\exp(E_0)/d^2$. Its derivative in $u$ has no denominator.
Reserve $\eta=0.05$ for Gaussian integration to obtain
$2\exp(E_{0.05}(y=0))/(d\sqrt{\pi\eta u})$. Both bounds are below
$5\times10^{-16}$ in exact arithmetic.

The [implementation](../../src/extraction/rc_snapshot.hpp) adds a
separate floating-point allowance and checks each shifted solve on the
original capacitor stencil. For each coefficient, sum absolute excitation
magnitudes per coordinate before taking the norm for scalar roundoff.
A separate bound covers interpolation for each launch. An error in
recurrence row $k$ perturbs the output through $T_k(X)$, with norm at
most one. This also lets us omit the high orders when the **sum** of
the remaining coefficient norms is small. Add that whole sum to the
error estimate. The solve residual costs
at most four times its norm, twice on the final row. Each probe must
pass its own error test before any result is returned. If that fails,
the regular projection and transient paths remain available. The
roundoff allowances are numerical estimates. The interval certificate
in `skew` applies to its separate continuous search.

On machines with a 53-bit `long double`, a two-word cosine transform
keeps its internal roundoff below that of the samples and the final
cast. An error of norm at most $u$ per sample stacks to at most
$\sqrt{N}u$. The DCT has norm $\sqrt{2/N}$. Cauchy-Schwarz over the
$N$ contractions then costs another $\sqrt{N}$. The total allowance
therefore scales as $\sqrt{2N}u$. The factor of 24 machine epsilons
in the sample allowance is an estimate for kernel evaluation,
compensated summation and rounding, not a bound on every math library.

## Independent checks

On Linux x86-64 with the public `_116_` first-pin schedule, `19bfdf5`
took 0.30 s for four voltage readings at 103.229 ps. Five exceeded
a 25 s cutoff. Streaming the reciprocal projections (`1f1b07a`)
measured 64 pins in about 4.6 s. The shared calculation returned
646 pins in 0.08 s, including the CLI process and JSON. The largest
absolute difference from a dense generalized eigensolve was 52 fV.
On the IHP I²C `_0317_` schedule, 1,973 receivers took 0.20 s and
agreed within 30 fV. These are individual runs at one time, with
the deck already constructed.

For mixed plate, injection and resistive excitation use a fresh random
tree and mesh campaign. Repeat without `--currents` to check voltages.

```sh
OPENBLAS_NUM_THREADS=1 python3 bench/spef/irregular.py --snapshot-ps 120.2 \
  --first 1212 --seeds 40 --sizes 53 81 96 144 225 295 383 509 \
  --subdivide --currents --jobs 4
```

## All taps of a distributed bus

How much does the answer change between two neighboring sections?
The [bus check](stagger.py) emits a SPEF, reads it back, observes every
node at one instant and checks the result against a separable solution.
The transverse modes come from a lane-sized symmetric eigensolve.
For an open line of $m$ resistors the longitudinal eigenvalues are
$4\sin^2((2k+1)\pi/(4m+2))$ for $0\le k<m$. This avoids recovering
a slow pole by differencing large numbers. With `--mesh` the extra
resistors require a second eigensolve. Use NumPy and allow about
1 GiB for the largest case. Omit `--save` to skip keeping the inputs.

```sh
OPENBLAS_NUM_THREADS=1 python3 bench/spef/stagger.py 240 1024 --seed 104 \
  --snapshot-ps 290 --save out/full-bus
OPENBLAS_NUM_THREADS=1 python3 bench/spef/stagger.py 155 243 --seed 104 \
  --snapshot-ps 290 --mesh --current
OPENBLAS_NUM_THREADS=1 python3 bench/spef/stagger.py 192 260 --seed 104 \
  --snapshot-ps 184 --plates
```

Add `--ammeters` to any of those commands to check every resistor,
including the bypasses, in SPEF endpoint order. A tree branch reads
directly from its signed normalized drop. When a mesh would need too
many separate current projections, read from the common nodal field
and include a rounding allowance based on $B|y|$ at both terminals.

A single simultaneous edge can also be expensive. Even with just one
input direction, building a continuous response for every current probe
can exhaust the projection budget. Use `--aligned` to hold every moving
lane to the same 10–20 ps ramp.

```sh
OPENBLAS_NUM_THREADS=1 python3 bench/spef/stagger.py 96 256 --seed 104 \
  --aligned --mesh --ammeters --snapshot-ps 190
```

At `a250bb7` this case exceeded a 7 s timeout on Linux x86-64. Reading
the mesh at one instant took 0.42 s with shared snapshots, including
deck input and JSON decoding. The largest discrepancy across 30,720
branch currents was 7.1 fA.

On Linux x86-64 the first deck at `01f7d48` exceeded a 45 s timeout.
With shared age bands and sparse launches `0fc2db6` returned all
245,760 readings in 7.7 s including JSON. Generating the input through
reading the output took 12.9 s. The largest difference was 14 fV.
This is a synthetic bus. Its separability helps the independent check.
Mirch sees individual R and C cards, without the lane structure.

On Linux ARM64, alternating two builds on the same machine gave these
medians over three CLI runs each. Both builds use the direct tree meter.
Only the shifted solves change precision. One voltage and one current
run shared the machine. The largest discrepancy is across all taps.

| 240 × 1,024, 290 ps | Wide factor | Binary64 with residual check | Largest discrepancy |
|---|---:|---:|---:|
| Voltage | 44.2 s | 19.3 s | 14.3 fV |
| Current | 44.6 s | 18.7 s | 19.1 fA |

These timings include reading the deck and decoding the JSON output,
excluding SPEF generation and the independent calculation.

Two limits matter here. A typical local minimum-degree order on this
grid needs more than a billion pair updates. If it exceeds the work or
storage limit Mirch retries with [nested separators](../../src/extraction/rc_separator.hpp).
A breadth-first level disconnects the surrounding levels even without
coordinates. Keep a thin balanced level until its interiors have been
processed. The retry fits the original limits of $2^{29}$ pair updates
and $2^{23}$ row entries. A highly connected network can still exceed
them. Also, the staggered launches have more than 256 combined intervals.
Snapshots can process up to 4,096, subject to the cost of scanning the
sources. On a voltage-driven tree, only the root resistors need drive
entries. A mesh or moving capacitor plate may require dense drives.
