# Crosstalk from two wires to a million nodes

Replay from the repository root after building. For external comparisons
install [ngspice and Xyce](../../docs/references.md) or pass `--refs DIR`
to select the directory containing `ngspice-47` and `Xyce-7.10.0`. Missing
tools stop the run before timing. A completed run can include accuracy
failures. Inspect the per-trial `pass` field or look for a score above 1.
Try `--engines extract ng-100 ng-40 --cases 4x8` for a small example.

```
python3 tests/extracted/check.py
python3 bench/extracted/race.py --engines extract generic-100 ng-100 ng-40 ng-20 xyce-100 xyce-20 --cases 4x8 8x32 16x64 32x128 --output out/scale.jsonl
python3 bench/extracted/race.py --ratio .3 --cases 2x1 8x32 8x33 --output out/edits.jsonl
python3 bench/extracted/race.py --engines extract --cases 1024x1024 --output out/mega.jsonl
```

Each of m independently voltage-driven wires has n equal sections sharing
1 kΩ and 1 nF. Couple adjacent taps by 0.5 times each grounded C. Start
uncharged. Apply 1 V to wire 0, hold the others at 0 V, stop at 5 µs.
Require the first 0.5 V crossing at the far end within 1 ns, the far victim
peak and both far voltages at 1 µs within 1 mV, and signed charge into each
of V0 and V1 within 1 pC. All six must pass. The second command with
`--ratio .3` changes coupling and appends a section per wire in separate
cold calls. No result or solve is reused.

The implementation recognizes the full resistor and capacitor graph,
projects onto axial sines and transverse cosines, then compresses mixed-sign
exponential sums in rate octaves. Chebyshev interpolation at N zeros over
[a,2a] bounds the absolute error of exp(−rt) by
2·4⁻ᴺ·(at)ᴺ exp(−at)/N! for every t ≥ 0. This also bounds the error of
the integral by 2·4⁻ᴺ/a. Scale by the sum of absolute weights in each
octave. N is 24. The interval search uses absolute weights from the original
poles to bound curvature. Near grazing crossings it can report uncertainty.
The bounds assume exact arithmetic. The implementation adds numerical
margins and checks the initial reconstruction.

The reference shares the transverse cosine basis. It solves the axial
recurrence at complex frequencies, inverts by Euler-averaged Bromwich sums,
and repeats with a different contour and order before accepting a reference.
The refined values must agree within one thousandth of each budget.
These are empirical checks. The small tests additionally compare all taps,
port currents and charge to RK4 on the physical circuit equations with a
tridiagonal capacitance solve, plus an analytic two-node pulse.

## Initial measurements

Times in ms are medians of three randomized cold script calls including
Python startup, text generation, simulator startup, input, solve, parsing
and JSON consumption. Scoring and reference work are outside the timer.
Run on a shared Linux host with one OpenMP and OpenBLAS thread. Mirch used
the dcaff84 solver with a local CLI dispatch before integration. For ngspice
KLU and serial Xyce the numbers after the names are maximum steps in ns,
with 1 ps initial step request and UIC. Generic uses rtol 1e−3, atol 1e−7.
Times are specific to the tested settings.

| Wires × sections | Extract | Generic 100 | ng 40 | ng 20 | Xyce 100 | Xyce 20 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 × 8 | 24.3 | 26.0 | 26.4 | 27.1 | 66.3 | 70.2 |
| 8 × 32 | 25.6 | 60.9 | 34.5 | 41.7 | 78.6 | 90.7 |
| 16 × 64 | 26.9 | 298.1 | 87.5 | 124.8 | 141.8 | 220.2 |
| 32 × 128 | 38.7 | failed | 458.8 | 738.9 | 458.2 | 907.6 |

ng 100 missed budgets on every row by 1.60 to 1.89 times. ng 40 came
within 0.994 of its tightest budget. Generic failed the backward error
check at time zero on 32 × 128. Peak child RSS on that row was 13 MiB
for Extract, 26 MiB for ng and 103 MiB for Xyce. Small RSS values can
include the launching interpreter's high water mark. The cold Extract
calls on the 0.3 coupling edit took 24.8 ms at 8 × 32 and 25.6 ms after
appending a section. Both passed.

On 1,024 × 1,024 the 116 MB deck and six queries took 5.50 s with
1,526 MiB peak child RSS. The crossing was 537.742051739 ns, victim peak
137.709110910 mV, and charges −1.49741736824 nC and 0.495069958776 nC.
The largest normalized difference from the refined reference was 3.0e−8
of budget. Competitors were not run at that scale. This is a structured
linear case with ideal step drives. Nonlinear receivers, changed coupling
graphs, staggered transitions and repeated sweeps require separate evidence.

A follow-up Xyce run with `minval=1e-21` on both FIND measurements
reproduced all six printed results on every table row at both step settings.
Replay now includes this guard against accepting a sample just before 1 µs.

## Irregular networks

With `--extract`, `projected-rc` handles 65 to 65,536 free RC nodes after
ideal DC rails are eliminated. Every free node needs positive grounded C
and a DC path. Mutual capacitors may connect arbitrary free nodes.
DC current sources are supported. Capacitor initial voltages must be
zero and caps on voltage-source rails take the ordinary path. The 96-node
independent test shuffles a nonuniform mesh with extra resistor chords,
a reversed rail, a current source, and a tridiagonal capacitance matrix.

Start a C-orthonormal basis V at the steady voltage. Each further vector
comes from solving (G + s C) x = C v with the previous basis vector v.
Group logarithmic shifts s to reuse numeric factors. Solve the symmetric
projected problem with Vᵀ G V to preserve passivity. For each decay mode
z exp(−λt), apply the original circuit matrices to obtain the physical
defect (G − λC)z. A small projected matrix alone cannot check this defect.

The passive evolution contracts in C norm. State error is at most initial
error plus the integral of the defect norm in C⁻¹. Replace C⁻¹ by the
diagonal upper bound from grounded capacitors. Treat the steady defect
separately. For the transient defect r use A = ∫‖r‖² and B = ∫‖tr‖²
over positive time. Cauchy–Schwarz with weight 1+(t/τ)², optimized over
τ, gives ∫‖r‖ ≤ √π (AB)^(1/4). A direct sum of the pairwise modal inner
products can cancel catastrophically. The orthogonal rational functions
in [residual.hpp](../../src/extraction/residual.hpp) first transform each
node's coefficients and then sum squares. The unit test includes modes
with opposite signs and relative rate separation 1e−12.

Convert this bound to each requested voltage or current. Reject a basis
if any error exceeds min(atol, 1e−8) in V or A, or the implied integral
error exceeds 1e−13 in V·s or C. Retry up to 112 vectors and otherwise
return to the ordinary solver. Crossing searches also include an error
margin for the first derivative. Peak searches allow an additional 32
times the evaluator margin for early termination. These are checks on
waveform error, without a fixed delay guarantee at arbitrarily small
slopes. Near a tangent the query can remain uncertain. Like the regular
solver, the analysis assumes exact arithmetic with empirical guards
for floating-point computation.

### Edited-wire controls

Triple only the coupling capacitor at the first tap between wires 0 and 1.
The reference applies a rank-one update to each complex-frequency KCL
solution, then repeats both Laplace inversions. Run the same scoring code
and budgets as above.

```
python3 bench/extracted/race.py --edit 3 --cases 8x32 16x64 32x128 --engines extract ng-100 ng-40 ng-20 xyce-100 xyce-20 --output out/modified.jsonl
python3 bench/extracted/race.py --edit 3 --cases 64x256 --engines extract ng-40 xyce-100 --repeat 1 --output out/modified-large.jsonl
```

Initial cold script medians in ms using the projected solver and local
CLI dispatch under shared-host load. Last row is a single observation.

| Wires × sections | Projected | ng 40 | ng 20 | Xyce 100 | Xyce 20 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8 × 32 | 59.5 | 54.0 | 63.3 | 119.7 | 133.6 |
| 16 × 64 | 120.3 | 114.4 | 164.2 | 222.0 | 303.7 |
| 32 × 128 | 329.4 | 513.3 | 844.3 | 594.5 | 1,183.1 |
| 64 × 256 | 2,717 | 5,535 | — | 3,722 | — |

ng 100 missed a budget on each of the first three rows. ng 40 was faster
on the two smaller grids. Projected peak RSS at 64 × 256 was 132 MiB
versus 72 MiB for ng 40 and 251 MiB for Xyce 100. The worst difference
between Projected and the reference on the four rows was 4.5e−6 of a
budget. CPU contention varied between runs, so compare large gaps only.

### Keep the array after a local edit

A changed coupling at any depth adds a signed outer product to the
capacitance matrix. In the original array coordinates write C = I + σvvᵀ
and G diagonal. Let U be the DC deficit and L the requested probe.
In Laplace space define R = (sI + G)⁻¹, K = vᵀRv, P = vᵀGRU and
D = LᵀRv. The output correction to the original array is
−σDP/(1 + σsK). Only the action of R on one vector matters.

Within each rate octave, project onto at most 24 Lanczos vectors from v.
Preserve the resulting positive self weights. Check moments for the actual
K, D and P against all the original modes. Bound K and D using the same
Chebyshev tail as the original solver and P via the derivative tail in
L¹. For σ = +1 the inverse kernel of 1 + σsK has nonnegative impulse
response with unit mass. For removal, the impulse mass is 1/(1−‖v‖²)
with a negative regular tail and unit net mass. This controls how much
an error in any transfer can affect the corrected voltage. A reduced
secular equation has one root between successive poles. Locate each
root by its distance from the nearer pole to protect almost-coincident
modes. Add back the old reduced response and subtract the new one from
the original deficit. See [rank_one.hpp](../../src/extraction/rank_one.hpp).

The earlier edited-wire comparison uses the general projection. The
same cases now select `coupled-edit` with at most 32 distinct probes and
16 million mode/probe combinations. The tests include shuffled edits at
different taps, decreases, increases, and a small perturbation against RK4.

```
python3 bench/extracted/race.py --edit 3 --timeout 40 --cases 32x128 64x256 1024x1024 --engines extract --output out/isolated.jsonl
```

With the CLI from 3486e25 plus this solver, three cold calls gave medians
67.6 ms, 144.9 ms and 8.49 s respectively. The 1,024 × 1,024 case used
1,647 MiB peak child RSS. It moved the first crossing by 0.901 ps and
changed each rail charge by about 0.977 pC. The largest difference from
the refined Laplace reference was 4.59e−7 of budget on that row.

### Change one R or shunt, or remove a capacitor

A single shunt change also alters C by rank one. With one missing link,
recover lane order from a different row and check that the two missing
endpoints agree. Both cases use the same secular solve. For a resistor
change, G becomes Λ + Δg wwᵀ in the original modes. Set y = Λ^(-1/2) x
and z = Λ^(-1/2) w. The new capacitance in y is (I + Δg zzᵀ)^(-1),
or I + (ΔR/R²) zzᵀ since zᵀz = R on a tree edge. The final DC profile
is unchanged. A probe of the edited input resistor uses its actual R.

```
python3 bench/extracted/race.py --element series --edit 2 --repeat 1 --timeout 40 --cases 1024x1024 --engines extract --output out/series.jsonl
python3 bench/extracted/race.py --element shunt --edit 0 --repeat 1 --timeout 40 --cases 1024x1024 --engines extract --output out/shunt.jsonl
python3 bench/extracted/race.py --element coupling --edit 0 --repeat 1 --timeout 40 --cases 1024x1024 --engines extract --output out/gap.jsonl
```

Single observations with the same CLI snapshot and the extended solver
gave 7.09 s, 8.93 s and 7.27 s. All six metrics passed in each run,
with worst disagreement 2.05e−6 of budget. On 8 × 32, ng 20 and Xyce 20
also passed all three changes. The small RK4 controls exercise internal
resistors and non-endpoint capacitor edits.

## Staggered opposing transitions

Use PWL and PULSE on the voltage rails, from settled wires or zero
capacitor voltages. The solver caches a compressed unit step response
for each distinct direction of the rail increments. Over a ramp of width
H the contribution of weight w at rate r is w(1−exp(−rt))/(rH).
Accumulate this together with the decaying history of every previous
segment. Propagate the original absolute mass by octave for curvature
bounds. Integrate the ramp with a series for 1−(1−exp(−x))/x near zero.
The tests include a 0.1 fs rise on a microsecond-scale network, signed
charge over clipped windows and second crossings across periods.

The finite event path handles up to 4,096 source intervals, 64 distinct
drive patterns and 1,024 pattern/probe pairs. Larger cases return to the
ordinary dispatcher. It does not require time steps between source knots.

```
python3 bench/extracted/race.py --stagger --edit 3 --cases 32x128 --engines extract ng-100 ng-40 ng-20 xyce-100 xyce-20 --output out/stagger-scale.jsonl
python3 bench/extracted/race.py --stagger --edit 3 --repeat 1 --timeout 50 --cases 1024x1024 --engines extract --output out/stagger-million.jsonl
```

Start settled. Raise the first drive from 0 to 1 V in 250 ns and drop
the second from 1 to 0 V between 600 and 800 ns. Triple the first coupling.
The reference inverts the integral of each step separately and differences
it at the ramp endpoints. On 32 × 128, medians of three cold script calls
were 97.3 ms for Mirch, 476.3 ms for ng 40, 749.0 ms for ng 20 and
893.3 ms for Xyce 20. ng 100 and Xyce 100 both missed a budget.
On 1,024 × 1,024 a single cold call took 9.83 s with 1,647 MiB child RSS.
The crossing was at 667.561648649 ns, the victim peaked at 1.13442736939 V
and rail charges were −1.98928207422 nC and +2.47564750292 nC. The largest
discrepancy from the refined Laplace calculation was 2.31e−7 of budget.
These measurements use the 3486e25 CLI snapshot with this solver.

## A million taps over a billion periods

```
python3 bench/extracted/billion.py --output out/billion-small.jsonl
python3 bench/extracted/billion.py --wires 1024 --sections 1024 --output out/billion-large.jsonl
```

Use the tripled first coupling with period 2⁻¹⁶ s, rise and fall P/16
and high plateau 3P/8. Ask for the first and billionth far-end 0.5 V
crossings, the billionth 50 mV victim crossing, both victim extrema,
final far voltage, signed drive charge and integrated far voltage. All
measurements run from the unexcited settled state.

For synchronous pulse rails, propagate the initial condition through
any shared delay. Form the closed periodic response at each compressed
pole plus one decaying startup transient.
Evaluate values and integrals directly. At fixed phase the mixed-sign
startup can have extrema over cycles. Bound the error of the endpoint
chord in cycle time or show monotonicity before using only the two end
cycles. For edges, bound voltage and slope variation over a block of
cycles. Skip the block only if these margins still permit a unique count
per period. Otherwise split and visit the earlier block first. The
search has a 512-block limit per query. The fast periodic route requires
at least 32 periods and identical timing on every moving rail.

The billion-period benchmark uses exactly representable absolute knots.
For decimal times the solver evaluates nominal phases if a bound on the
source perturbation from binary64 rounding fits atol + rtol·max|drive|.
It also requires every nonzero phase to exceed eight times the absolute
rounding allowance. Map nominal phase endpoints onto the rounded corners.
The input then agrees at corresponding phases. Bound the change in phase
slope by twice the time allowance divided by the shortest phase length.
A normalized pole deficit z obeys z′ = −r z + u′. Phase scaling by 1+ε
adds a forcing term −rεz. Bound |z| by both unity and the maximum input
slope divided by r. Include these voltage and derivative margins in edge
counting and include the displaced initial transient separately. The
returned times, extrema and integrals are nominal. Rounding can leave
an edge uncertain or send the deck back to the ordinary solver.

One cold observation per case with the 3486e25 CLI plus this solver
gave the following complete script times.

| Wires × sections | 4 explicit periods | 8 explicit periods | Billion-period pulse |
| --- | ---: | ---: | ---: |
| 32 × 128 | 124 ms | 166 ms | 142 ms |
| 1,024 × 1,024 | 8.67 s | 9.09 s | 7.73 s |

The million-node pulse used 1,788 MiB peak child RSS. The victim extrema
were +125.701462083 and −125.407274669 mV. The final drive charge was
−0.122688597816 pC.

The explicit checks use PWL rollouts through the same spatial solver.
For this particular period, phase-relative events and charge settle in
four periods. Verify this at eight, then compare the long run with the
same extrapolation, allowing four output ulps or the per-metric limits
in the script. This checks the time skipping but shares spatial errors.
Separately, the two-wire analytic test verifies a threshold that crosses
only during startup and a lower threshold that crosses in every period,
plus the actual integrated KCL charge. The test also compares two
opposing pulses with a clipped, explicitly expanded 37-cycle PWL run
and a delayed 16.7 ns decimal period with a 64-cycle rollout and its
billionth crossing. No billion-period competitor was measured.

### Shuffled stress check

`make out/check-extracted && out/check-extracted 2048` compares accepted
small arrays with a dense eigensolve on the physical matrices. Vary source
polarity, shuffle cards, change one R, shunt or mutual C, or delete a
coupler. Sweep the coupling ratio over five decades and the edit multiplier
over four. The 2,048-seed run accepted 1,985 cases. The 63 remaining
cases all deleted an edge in a one-row network, leaving no intact row
from which to recover wire order. These use ordinary dispatch. Every
accepted voltage, volt-second and charge probe agreed within 1e−10
of its reference scale (1 V, 1 µV·s, or 1 nC).
