# Could a slower readout be quieter?

Two 10 pF storage nodes each have a 100 kΩ return. A 10 kΩ link lets them
exchange charge. A readout subtracts their voltages with a 24 µV RMS
thermal noise budget. Can any time separation work?

```sh
out/mirch noise bench/noise/skew.cir --difference left right 0 \
    --difference left right 150n --difference left right 2u
```

| Time between samples | RMS of the difference | Meets 24 µV? |
|---|---:|---|
| 0 | 28.789 µV | No |
| 150 ns | 22.133 µV | Yes |
| 2 µs | 27.798 µV | No |

Even the complete joint distribution at one instant misses this effect.
In the [circuit](skew.cir) the common and differential modes have equal
variance kT/C and different decay rates. In normalized coordinates the
common mode is (a+b)/√2 and the differential mode is (a−b)/√2. Thus at
one instant a and b have zero covariance. After a lag d the differential
mode has lost its memory more quickly. The variance of the subtraction is

```text
kT/C × (2 − exp(−d/τ) + exp(−21d/τ)),    τ = 100 kΩ × 10 pF.
```

The minimum occurs at τ ln(21)/20, about 152 ns. This example isolates
thermal noise. It assumes nonloading, instantaneous observations of a
linear circuit in equilibrium. The signal may change between the samples
and a real sampling switch can disturb both nodes.

## Ask the same question on your circuit

Use `noise --difference FIRST SECOND LAG` with an AC deck. Both names
select voltage magnitude observations. Mirch uses their signed terminals
to compute the RMS fluctuation of FIRST(t) − SECOND(t + LAG) in volts.
Repeat the option for more pairs. Select the same probe twice for
correlated double sampling. The lag is nonnegative. Checked circuits
require time units.

```sh
out/mirch noise examples/filter.mi --experiment bandwidth \
    --difference amplitude amplitude 1us --kelvin 300
```

The calculation includes the full classical spectrum. The AC frequency
and signal amplitude play no role. The network may contain positive
resistors and capacitors and ideal independent sources. Every node needs
a DC return through resistors or voltage sources. All resistors share one
temperature, by default the analysis temperature. Specify the common
bath in kelvin with `--kelvin`. For other devices, band limits, injected
noise or muting, use the [spectral calculation](README.md) separately.

Inspect each item in `differences`. A bare resistor has infinite noise
power at infinite bandwidth in this model. A capacitor between two nodes
can filter their difference while leaving their common voltage unfiltered.
Simultaneous subtraction can then give a finite answer, yet any nonzero
separation gives `unbounded_white_noise` and `rms: null`. Exit 1 preserves
other answers. See the [floating capacitor test](../../tests/noise_samples/check.py).
A circuit, model or numerical failure exits 3 with a diagnostic.

## Give the sampler a finite aperture

Use `--aperture TIME` to average each probe over a rectangular window of
the same positive duration. The lag is the separation of the starts,
including when the windows overlap. The readout still draws no current.
On the same two-node circuit a 100 ns aperture cuts the simultaneous
result to 21.436 µV. This time both the simultaneous and 150 ns cases pass.

```sh
out/mirch noise bench/noise/skew.cir --aperture 100n \
    --difference left right 0 --difference left right 150n
out/mirch noise bench/noise/divider.cir --aperture 1u \
    --difference noise noise 500n --difference noise noise 1u
```

The [resistive divider](divider.cir) has a 5 kΩ Thevenin resistance R.
The overlap cancels. Two samples of width w separated by d have difference
variance 4 k T R min(d/w, 1)/w. The results above are 6.437 and 9.104 µV.
When d reaches w the two averages are independent in this white model.

## Calculating the entire spectrum without sampling it

Short the noiseless voltage sources. In each mode of G v = λ C v, normalized
to unit capacitive energy, a thermal fluctuation has variance kT and
autocorrelation exp(−λd). G and C are the conductance and capacitance
matrices. A direction in the null space of C has white noise. The code
detects such directions by testing the net weight on each capacitor island.

For probe weights p and q in one finite mode, put x = λd. The contribution
to difference variance divided by kT is

```text
(p − q)² (1 + exp(−x))/2 + (p + q)² (1 − exp(−x))/2.
```

Both terms are nonnegative even when a pair of samples almost cancel.
At zero lag only the first term remains. A capacitive solve against the
difference probe gives the answer directly.

At positive lag the [solver](../../src/noise_samples.cpp) uses sparse
shifted systems. The direct method approximates two smooth scalar
functions in s = (8 − x)/(8 + x), using 40 Chebyshev coefficients for
each. It applies these polynomials to the voltage vectors from capacitive
solves on the difference and sum probes.

```text
h(s) = sqrt((1 + exp(−x))/2)
g(s) = sqrt((1 − exp(−x)) (8+x)/(2x))
```

The matrix representing s is 2 K⁻¹ C − I with K = C + d G / 8.
The recurrence reuses a sparse factorization of K for all probes at that
lag. No eigensystem is formed. The first term uses the capacitive energy of
the filtered difference. The second needs the removed factor x/(8+x).
For the filtered sum u this amounts to minimizing

```text
(u−y)ᵀ C (u−y) + (d/8) yᵀ G y
```

at y = K⁻¹ C u. At very short lags the code solves for the small increment
u−y directly. This resolves cases where subtracting two almost equal
correlations would return zero.

A physical check evaluates the original branch drops. Routing the residual
currents along a spanning tree bounds the solve error in the energy norm
in exact arithmetic. The implementation refines difficult solves and
rejects an estimated residual effect exceeding 10⁻⁷ of the RMS result.
The estimate excludes coefficient approximation and some floating-point
effects. It provides no end-to-end error certificate.

### Sharing the work across lags

For instantaneous samples, group nearby lags between d₀ and 8d₀. Fix
α = d₀/8 and K = C + αG. Write z = αλ and ρ = d/α, so 8 ≤ ρ ≤ 64.
The two scalar weights become

```text
(1 + exp(−ρz))/2
(1 − exp(−ρz)) (1 + z)/(2z)
```

The second expression leaves z/(1+z) in the quadratic form
M = C − C K⁻¹ C. Both weights are at least 1/2. For each probe pair,
compute moments of the Chebyshev polynomials in (1−z)/(1+z) once, in
the C and M metrics respectively. The identities T₂ⱼ = 2 Tⱼ² − 1 and
T₂ⱼ₋₁ = 2 Tⱼ Tⱼ₋₁ − T₁ give 40 moments from 21 shifted solves per
nonzero probe combination. Each additional lag for this pair then needs
just 40 scalar evaluations, independent of network size.

`stats.moment_tables` counts these tables. If estimated recurrence errors
exceed 10⁻¹² of the initial norm, the solver retries with the direct
method and counts the attempt in `stats.direct_retries`. These checks
cover the linear solve residuals. Polynomial approximation and arithmetic
roundoff still need independent tests.

### Averaging over a finite window

For a rectangular aperture w, set x = λw. Direct integration of the mode
correlation gives two normalized quantities. The mean-square average is
D = 2(x − 1 + exp(−x))/x². Its covariance with a point at the boundary
is B = (1 − exp(−x))/x. Two disjoint windows with a gap g therefore have
covariance B² exp(−λg). Their variance minus covariance is the sum of two
nonnegative pieces,

```text
D − B²  +  B² (1 − exp(−λg)).
```

The solver uses shifted solves on C + (w/8) G for the first piece and
for B, then the point-sample calculation for the gap. The shifted system
retains algebraic nodes, so the white modes contribute even when C is
singular. For overlapping windows of one probe, the subtraction leaves
two disjoint intervals of width d, separated by w − d. Scale the result
by d/w in amplitude. For different probes, recover the cross term from
the difference between the variances of the sum and difference probes.
The [independent checks](../../tests/noise_samples/check.py) integrate the
original overlapping correlation in 120-digit decimal arithmetic.

## Check beyond two channels

```sh
python3 tests/noise_samples/check.py out/mirch
python3 bench/noise/grid.py --side 64 --repeats 3
```

The tests compare an irregular network with an independent time integral
and include a lag of 10⁻²⁴ time constants. The [grid trial](grid.py)
checks an anisotropic mesh against every spatial mode. On the 64 × 64
grid a 150 ns lag gave 19.333853 µV RMS. The largest relative error across
the following cases was below 2 × 10⁻¹⁵ in one Linux x86-64 trial.

| Circuit and query | Direct time | Shared moments | Factorizations | Solves |
|---|---:|---:|---:|---:|
| 64 × 64, 150 ns | 89 ms | 72 ms | 2 → 2 | 81 → 44 |
| Same, 17 lags from 125 ns to 1 µs | 929 ms | 75 ms | 18 → 2 | 1377 → 44 |
| 65 × 64, 150 ns | 86 ms | 74 ms | 2 → 2 | 81 → 44 |

These are medians of three trials on a shared host. To compare builds,
pass `--mirch PATH` to the same script. The baseline used the direct
method before moment sharing. Timings include generation, a fresh process
and JSON consumption. The independent check runs outside the timer.
Peak child RSS was about 30 MiB, cumulative over the trials.
