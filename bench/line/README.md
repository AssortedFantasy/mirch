# Lossless line checks

From the repository root after `make`, install
[ngspice and Xyce](../../docs/references.md) or set `--bin DIR` to the
directory containing `ngspice-47` and `Xyce-7.10.0`.
Both commands run all nine problems in all
three engines. The optional JSONL captures input hashes, samples, budgets,
errors, elapsed times and failures. Values and levels use V or A as named
by the probe. Crossing results use s.

```sh
python3 bench/line/check.py --step 1 --output out/line-1.jsonl
python3 bench/line/check.py --step 0.5 --output out/line-half.jsonl
```

## Physical checks

A matched 50 Ω source ramps 0 to 1 V in 100 ps, starting at 500 ps.
The line has Z₀ = 50 Ω and TD = 1 ns. Both reference maximum steps above
are in ps. Both use relative tolerance 1e−6. Mirch uses 1e−5 and no step
cap. Each engine gets a fresh process. The elapsed times include deck
rendering, simulation and reading the requested answers. Use repeated
interleaved measurements before making any speed comparison.

* 25, 50 and 100 Ω terminations yield 1/3, 1/2 and 2/3 V. Shift the
  ramp by 3.7 ps and check launch, half rise, first return and source
  current. Budgets are 1 mV, 1 ps and 20 µA.
* A 315 ps open stub at the input junction of a matched line initially
  halves the impedance seen by the source. The far samples follow 1/3,
  5/9, 13/27 V as the stub returns with −1/3 reflection at the junction.
* With 1 pF across the 100 Ω load the retarded drive sees a time constant
  of 100/3 ps. Integrate the finite ramp analytically. For the diode load,
  bisect the monotone Shockley current balance on the plateau. Both tests
  require 10 µV absolute error, including the delayed return.

At Mirch revision `a1a737a` all 27 engine/case pairs passed at each reference
setting. Worst absolute errors in µV on the two sensitive cases were

| Case | Mirch | ngspice 1 ps | ngspice 0.5 ps | Xyce 1 ps | Xyce 0.5 ps |
| --- | ---: | ---: | ---: | ---: | ---: |
| Capacitor | 3.096 | 9.803 | 6.199 | 0.371 | 0.281 |
| Diode | <0.001 | 0.101 | 0.101 | 8.498 | 8.498 |

## A measurement can miss by a whole picosecond

This command intentionally restores the default Xyce FIND AT tolerance.
The capacitor case should fail the same 10 µV limit.

```sh
python3 bench/line/check.py --xyce-default-at --output out/line-default.jsonl
```

With a 1 ps maximum step, Xyce 7.10.0 reported 156.558355 mV at 1.55 ns.
Its underlying trace had exactly that sample about 0.802 ps too early,
at 1.5491984375 ns. The analytical value is 160.695591 mV. Refining only
the maximum step to 0.125 ps left 4.871 mV error. The reference code
[sets a 1e−12 default](https://github.com/Xyce/Xyce/blob/Release-7.10.0/src/IOInterfacePKG/Output/N_IO_MeasureBase.C#L69)
and [accepts an early sample inside that tolerance](https://github.com/Xyce/Xyce/blob/Release-7.10.0/src/IOInterfacePKG/Output/N_IO_MeasureFindWhen.C#L408-L417).
The regular harness specifies `minval=1e-21` on each Xyce FIND AT. At the
original 1 ps maximum step this returned 160.695308 mV.

## Time to the billionth crossing

```sh
python3 bench/line/scale.py out/mirch
```

This generates the [periodic mismatch](../../tests/line/billion.cir) at
four lengths. Eleven interleaved fresh processes per length included deck
generation, stdin, simulator startup, six measurements, shutdown and JSON
decoding. The outer Python interpreter stayed resident. Checking each answer
against a geometric sum ran outside the clock. Filesystem caches were
uncontrolled. At `07d8c9e` on x86-64 Linux, GCC 13.3 with the default
`make` build and CPython 3.12.3, child peak RSS was 14,080 KiB and all
44 runs passed.

| Periods | Median ms | Range ms |
| ---: | ---: | ---: |
| 10 | 0.8915 | 0.8695–1.1682 |
| 1,000 | 0.8939 | 0.8775–1.1354 |
| 1,000,000 | 0.9165 | 0.9008–1.1148 |
| 1,000,000,000 | 0.9167 | 0.9039–1.0976 |

The [eligibility checks](../../tests/line/README.md) matter. At this
revision changing `T1.td` from 1 ns to 1.000000001 ns broke alignment.
Direct propagation then exceeded the deck's 16-step limit. That case
motivated the following second method.

## Detuned pulse clock

```sh
out/mirch tests/line/billion.cir T1.td=873p
python3 bench/line/scale.py --detuned
```

At `ed7609c`, the [bounded echo series](../../tests/line/README.md#off-grid-returns)
handles both the small detuning and an 873 ps flight time. The latter gives
a peak of 0.490319867245 V and billionth 0.25 V rise at 1.999999999408415 s.
Using the same timing protocol, all 33 detuned runs passed the separate
100-echo checks and child peak RSS was 14,080 KiB.

| Periods | Median ms | Range ms |
| ---: | ---: | ---: |
| 1,000 | 2.7558 | 2.6140–3.6038 |
| 1,000,000 | 2.6810 | 2.6086–3.0878 |
| 1,000,000,000 | 2.8569 | 2.6667–3.2178 |

## Coupled lumped interconnects

The [4 Gb/s backplane](backplane.md) pairs reflection sweeps with
three receiver phases and checks 300 transient readings against ngspice.

## Spliced lossless lines

```sh
python3 bench/line/splices.py --jobs 4 --mirch out/mirch --out out/splices.json
```

A line drawn in several sections of equal impedance should behave like a
single cable. With a matched source, every tap sees half the drive before
the load reflection. The output reaches the divider voltage after the sum
of the flight times, and one return brings the input to that same voltage.
The experiment varies section count, impedance, load, excitation, reference
voltage and port direction. It reads every intermediate tap.

At `a5df725` 72 of 2,880 circuits hit a 12,000-step cap. On a uniform
72.013 Ω line, forming the reflected slope by subtracting two independently
rounded values launched tiny echoes. They split again at each splice.
In the PWL path a two-branch KCL identity now passes the incoming wave
directly through an equal-impedance splice, adjusting for port orientation.
All taps remain in the nodal solve. All 2,880 cases finished in at most
67 steps on Linux x86-64. Worst voltage error was under 4 fV and worst
crossing error under 0.001 attoseconds. A 10 µΩ impedance step and a
100 Ω shunt are separate controls in the [line check](../../tests/line/check.py).
Distinct impedance steps can generate many physical echoes.

## Inside a cable after a billion cycles

```sh
python3 bench/line/taps.py --mirch out/mirch --jobs 4
```

Let τ be the cable flight time and h the travel time to a tap. The
forward launch arrives there at h and the load reflection at 2τ − h.
Both return every 2τ with amplitude multiplied by the product of the
two terminal reflection coefficients. The [long pulse solver](../../tests/line/README.md#off-grid-returns)
adds these contributions at their own phases. Two taps on the same
line can see different logic levels.

At `b7b7ac5`, splitting the [billion-cycle example](../../tests/line/billion.cir)
into 250, 500 and 250 ps sections exhausted its 16-step cap. Now the
1,000,000,000th 200 mV rising crossing at the first splice occurs at
1.99999999876 s. A prior reflection contributes 1/6 V while the next
forward edge rises by 1/3 V in 100 ps, so the crossing occurs 10 ps
into the ramp. The [test](../../tests/line/check.py) also compares
a shorter, detuned run against every ordinary PWL arrival.

The optional command above sums 96 round trips directly, reducing the
binary64 times modulo the period in exact integer ticks. Its remaining
tail is below 1e−18 V. With 256 combinations of section counts, delays
and terminating resistances on Linux x86-64, all 4,416 single-ended and
differential readings agreed within 2.23e−16 V. The fast path used zero
transient steps. A shunt, an impedance change, a requested trace or an
ambiguous crossing can still require full propagation.
