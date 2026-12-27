# Compiling switching circuits

## Why a small voltage change cannot certify a compact stamp

An experimental bypass in `0fdc8c0` kept the last exactly evaluated bias
and reused I, Q and their derivatives for small voltage changes. The trial
current was I + G ΔV and the trial charge was Q + C ΔV. Every terminal
had to pass a curvature estimate based on thermal voltage and the static
current derivatives. At 27 °C, rtol 10⁻⁴ and atol 10⁻⁷ the radius was 1 µV.

[One BSIM4 transistor](taylor.c) disproves this test for charge. Use a
4.8.3 NMOS with CAPMOD=0, VTH0=0.45, U0=0.05, W=1 µm and L=180 nm.
Ground source and bulk, set the drain to 0.7 V and move the gate from
0.16670025 V to 0.16670075 V. The 0.5 µV move passes every current
check. The largest ratio to a permitted current error estimate is
7.30 × 10⁻¹⁰. Yet it crosses the depletion boundary of the charge law.

| Quantity | Reused tangent | Evaluated at trial |
|---|---:|---:|
| Gate charge increment | 1.32384 × 10⁻²¹ C | 1.89227 × 10⁻²¹ C |
| Gate self-capacitance | 2.64767 fF | 3.97848 fF |

The incremental charge is 30% low. A never-updated exact anchor prevents
drift but cannot bound an independent charge slope. This is a local stamp
counterexample. It does not measure the downstream error on a switching
time. [The parallel plan](../../models/osdi/README.md#connected-switching-chains)
keeps exact model calls at changed biases.

After the [BSIM4 build](../../models/bsim4/README.md), replay the
counterexample against the ordinary adapter. Exit zero means that the
proposed test would accept a charge increment error above 25%. Exit two
indicates model setup or evaluation failure.

```sh
cc -O2 -std=c11 -Imodels/bsim4 bench/compiler_jit/taylor.c out/bsim4.a -lm -o out/taylor
out/taylor
```

## Compiling the exact model

A 200,000-call kernel experiment suggested 1.72× for changing the
BSIM4 C build from `-O2` to `-O3`. That magnitude did not carry over to
[complete scripts](bsim.py). On the largest chain, elapsed time dropped
about 4–5%. The archive grew from 1,796,996 to 2,172,812 bytes. Both builds
use ordinary floating-point rules and target the default architecture.

For each trial, generate two RC-loaded inverter chains, start a new process,
solve the first chain, change the second pull-down width, restore it, then
solve a chain with two more stages. Read the second-stage crossing, final
output and integrated supply current. Reject any difference in status,
results or non-timing solver statistics. All rows agreed. These synthetic
4.8.3 chains use separate 10 Ω contacts and 200 Ω wires. The timing includes
generation, input, all four solves and JSON consumption on warm files.

The table shows two sessions of seven alternating trials on one allowed
logical CPU on a shared Linux x86-64 machine, GCC 13.3, revision `e1c619e`
with the combined model target and only the C optimization level varied.
Wall and CPU times are medians in milliseconds. RSS is the highest child
peak in KiB over both sessions. The short case reverses under contention.

| Stages | Wall O2 | Wall O3 | CPU O2 | CPU O3 | RSS O2 / O3 |
|---|---:|---:|---:|---:|---:|
| 8 | 132 / 104 | 101 / 111 | 120 / 90 | 90 / 100 | 7680 / 7680 |
| 32 | 380 / 676 | 373 / 649 | 370 / 670 | 370 / 640 | 7936 / 7936 |
| 100 | 1237 / 1254 | 1189 / 1191 | 1230 / 1240 | 1180 / 1180 | 8820 / 9020 |

To repeat, use a clean combined build with the configured source trees,
GNU time and an allowed logical CPU in `CPU`. Link the same solver objects
to a private copy of the previous C build.

```sh
make -sj4 models NGBUILD="$NGBUILD" NGSOURCE="$NGSOURCE"
dest=$(mktemp -d)
cp models/bsim4/*.[ch] "$dest/"
sed 's/-std=gnu11 -O3/-std=gnu11 -O2/' models/bsim4/build.sh > "$dest/build.sh"
sh "$dest/build.sh" "$NGBUILD" "$dest/old.a"
c++ out/models-build/*.o "$dest/old.a" -pthread -ldl -lm -o "$dest/old"
taskset -c "$CPU" python3 bench/compiler_jit/bsim.py "$dest/old" out/mirch-models
```

## The missing reverse edge

A temporary native-code timing prototype solved an inverter chain one
stage at a time. It kept the wire capacitance in the wire equation and
omitted the next stage's gate charge. Its 553–567 ms compilation latency
and warm timings cannot establish a crossover for an equivalent solve.
A gate-to-drain capacitor creates a reverse dependency even when both
channels are off.

[Hold the preceding driver at zero](reverse.cir) through 200 Ω and drive
the next drain pair by 1 V in 1 ps. The wire has 2 fF, the two gates add
1 fF to fixed rails and 0.4 fF to the moving drains. The wire equation is

```text
3.4 fF × dVg/dt + Vg / 200 Ω = 0.4 fF × dVout/dt
```

With a 0.68 ps time constant and 0.4 mA forcing during the ramp, the exact
peak is 80 mV × (1 − exp(−1/0.68)) = 61.616778 mV. One ps later the wire
retains 14.158936 mV. The one-way equation predicts zero for both.
Run `out/mirch --generic bench/compiler_jit/reverse.cir` to exercise both
gate stamps in the ordinary solver. At `e1c619e` the errors were below
5 nV. A specialized solver must keep these reciprocal Jacobian entries
or prove that the requested control is fixed.

## A bound changes a measured diagnostic

The shorter residual path in `0fdc8c0` returned an upper bound as
`stats.worst_backward_error` when it could certify acceptance in double
precision. A 1 V ideal source driving 1 Ω demonstrates the change. With
`--generic` the measured backward error is zero but the bound reports
6.6613381477509491 × 10⁻¹⁶. Both solvers report −1 A. Keep a certified
upper bound separate from a measured maximum when comparing future
implementations. Save the following as a deck and run an operating point.

```spice
V1 one 0 1
R1 one 0 1
.op
.measure current i(V1)
.end
```
