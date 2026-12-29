# Bulk CMOS driving a FinFET inverter

[buffer.cir](buffer.cir) connects BSIM4 4.8.3 and BSIM-CMG 111.2.1 devices
in a single nonlinear system. These are synthetic devices on separate
0.8 V supplies with a common ground. The driver sees the receiver gate
charge, an explicit 1 fF capacitance at `mid` and 0.2 fF of coupling to
`out`. The receiver drives 2 fF. The coupling makes the receiver's
response relevant to the driver throughout a transition.

## Reproduce

[Install the combined example](../../docs/models.md#build-the-example-once)
and run these commands from the project root. Set `NGSPICE` to the ngspice
47 executable built with OSDI.

```sh
out/models/mirch run models/mixed/buffer.cir
out/models/mirch inspect models/mixed/buffer.cir
python3 models/mixed/check.py out/models/bin/solver out/models/bsimcmg.osdi "$NGSPICE" --report
```

An alternative developer build uses the configured ngspice tree described
in the [BSIM4 guide](../bsim4/README.md). Set `NGSOURCE` to the ngspice
source tree and `OSDI` to a trusted [CMG module](../osdi/README.md).
No module loads automatically with this binary.

```sh
make -j4 models NGBUILD="$NGBUILD" NGSOURCE="$NGSOURCE"
out/mirch-models run models/mixed/buffer.cir --osdi "$OSDI"
make check-models NGBUILD="$NGBUILD" NGSOURCE="$NGSOURCE" OSDI="$OSDI" NGSPICE="$NGSPICE"
```

## What the regression covers

- The four transistors alternate by family in the input. The compact
  models add four bulk contact voltages and six FinFET contact and gate
  voltages. All three voltage-source currents must still be addressed
  correctly after each insertion. The circuit has 18 unknowns in all.
- [check.py](check.py) compares the two internal signal voltages and both
  supply currents at a 0.41 V input bias and with unit 1 GHz AC excitation.
  The componentwise limits are 1 nV and 1 pA. It replays source and load
  edits, changes both private topologies and both device geometries, then
  deliberately fails one CMG instance after bulk model setup. Every valid
  result must equal a fresh solve.
- The transient compares four 0.4 V crossings and both signed supply
  current integrals with ngspice. The external simulator uses its native
  BSIM4 device and the same OSDI library. This checks the integration of
  the devices with two solvers. The references share the device equations.
  The maximum step, relative tolerance and voltage tolerance in Mirch
  progress from 1 ps, 1e-5, 10 nV through 500 fs, 5e-6, 5 nV to 250 fs,
  1e-6, 1 nV. ngspice uses second-order Gear with 150 fs and 50 fs caps
  and a separate trapezoidal run capped at 25 fs. Each refinement and the
  change of method must fit within 20% of the cross-solver limits of
  0.1 ps and 0.005 fC. See the [temperature sweep](#temperature-sweep).

## Worker dispatch

For transient plans with at least 16 devices of each family, equal lane
counts and exclusive ownership of each mutable handle within a lane,
the families share a single worker pool. Each lane evaluates its assigned
bulk devices followed by its FinFETs. Workers write private currents and
charges and disjoint derivative ranges. One barrier precedes collection
in circuit order. The caller can run both families serially while the pool
sleeps if scheduling delays make dispatch too expensive. Each family
retains its own lane cap and ownership checks. A combined team counts
both families for the [startup decision](../bsim4/README.md#worker-dispatch).
Different caps or mappings can lead to independent dispatch.

[check.py](check.py) drives 128 interleaved pairs with contact and gate
resistances, changes both geometries in a reused session and restores the
original deck. On Linux it compares all measurements and solver statistics
except timing on one, two and all allowed CPUs.

One cold CLI run of the public
[coupled fabric](../../bench/unfamiliar/05_mixed_rc_fabric/fabric_coupled.cir)
took 96.97 s wall, 411.44 s user plus system and 15,544 KiB peak RSS at
`1a80021`. With the shared pool, retry policy and the unchanged-residual
optimization in `7b19c14` the same command took 74.53 s wall, 315.97 s
user plus system and 15,724 KiB peak RSS. A preceding build with the
same schedule took 87.48 s. Timings include deck read through JSON output,
exclude compilation and vary with host load. All five measurements and
every solver statistic except timing matched, including 86,721 accepted
steps, 2,587 rejections and 522,729 Newton iterations. This comparison
isolates scheduling and linear work from changes to accuracy.

```sh
/usr/bin/time -f '%e %U %S %M' out/mirch-models --osdi "$OSDI" \
    bench/unfamiliar/05_mixed_rc_fabric/fabric_coupled.cir
```

### One process or sixteen?

An external sweep can already fill a machine. How much time goes into
managing threads inside each process? [parallel.py](parallel.py) runs
independent CLI solves of the same deck concurrently. It builds arrays
of identical inverter chains with ideal shared drives. The two
[local process projects](../../docs/pdk.md) needed under `out/process`
are `asap7-corners` (all corners and CMG 107 module) and `sky130`.
Use two combined release builds with the same model sources.

```sh
env -u MIRCH_THREADS python3 models/mixed/parallel.py "$baseline" out/mirch \
    --process out/process --workers 16 --repeat 3 >out/arrays.jsonl
```

Median seconds over three trials on one 16-core Linux x86-64 host.
Each pair compares `23a2f1d` with the combined solver and worker changes.
Order alternates by trial. Wall time includes generating one deck per
batch, launching the children and parsing their results. CPU seconds
sum child user and system time.

| Kit and devices | One process, wall | Sixteen processes, wall | Sixteen processes, CPU |
|---|---:|---:|---:|
| ASAP7 256 | 0.397 → 0.404 | 1.372 → 0.453 | 39.21 → 6.86 |
| ASAP7 512 | 0.644 → 0.718 | 1.877 → 0.781 | 52.21 → 12.23 |
| SKY130 192 | 0.832 → 0.821 | 2.042 → 0.901 | 58.43 → 14.06 |
| SKY130 600 | 2.739 → 2.811 | 6.304 → 3.132 | 171.59 → 49.43 |

Every replica matched its own build's step count and sampled voltage
exactly. The largest voltage change between builds was 35.6 nV. This
single sample cannot establish waveform accuracy. The new solver also
took 20–32 fewer steps per run. A single 512-device process took 11%
longer. For latency-sensitive work compare [one active chain with
replicas](../osdi/README.md#two-192-device-plans) and try explicit
[thread limits](../../docs/stream.md#use-several-cpu-cores). Host load,
core count and activity change the result.

### When identical copies can share a solve

The automatic transient path can now solve one representative per
[equal component](../../tests/quotient/README.md#voltage-only-compact-arrays)
in ideal voltage-driven compact arrays. Add `--generic` to the
`parallel.py` command to time the complete array without this reduction.
To reproduce the comparison below, use `0d0c0a0` as the baseline.

```sh
env -u MIRCH_THREADS taskset -c 2-5 python3 models/mixed/parallel.py "$baseline" out/mirch \
    --workers 2 --repeat 3 >out/arrays.jsonl
python3 models/mixed/replicas.py out/mirch out/models/bsimcmg.osdi
```

Median wall seconds on four logical CPUs of a shared x86-64 Linux host.
The two-process column times both concurrent solves together. Load varied
enough that two of the largest solves finished faster together than one.

| Kit and devices | Unknowns | One process | Two processes |
|---|---:|---:|---:|
| ASAP7 256 | 1156 → 76 | 0.718 → 0.066 | 0.723 → 0.097 |
| ASAP7 512 | 2308 → 76 | 1.132 → 0.071 | 1.285 → 0.102 |
| SKY130 192 | 676 → 60 | 0.930 → 0.253 | 1.528 → 0.324 |
| SKY130 600 | 2104 → 88 | 3.834 → 0.358 | 3.036 → 0.477 |

The sampled ASAP7 voltages changed by 8.4 pV. The largest SKY130
difference was 29.6 nV. The SKY130 step counts changed by seven in
opposite directions. [replicas.py](replicas.py) checks crossings, both
copies, a distinct third chain and total supply charge separately. A
shared supply impedance, coupling element or current measurement requires
the full array. Layout and mismatch can erase the entire benefit.

## Predicting the next nonlinear correction

A simulation can spend three iterations and two factorizations resolving
a charge a tiny distance from its initial tangent. Can the previous
step tell us how far the new tangent will miss? The
[SDIRK predictor](../../tests/transient/README.md#predicting-curvature-on-compact-model-circuits)
uses that estimate only for an initial guess. The full compact laws
still supply every residual, charge and derivative.

Use two [combined binaries](../../docs/models.md) built with the same
options and model archive. Set `baseline` to a build from the public
snapshot `5691704` and `candidate` to the build under test.

```sh
python3 models/mixed/steps.py "$baseline" "$candidate" "$OSDI" "$NGSPICE" \
  --repetitions 4 > out/mixed-steps.json
```

Each timed trial writes two decks, launches one process, simulates the
buffer, widens Mbn from 1 to 1.1 µm, undoes that edit and inserts 220 Ω
between the output and its load. It reads and checks all four rising
and falling crossings and both signed supply charges on **each** circuit.
Reference generation is separate. ngspice 47 Gear refines its maximum
step from 150 to 50 fs and must agree with the 25 fs trapezoidal run
on each circuit. The two solvers share the device equations.

| Four solves per process | Accepted / rejected | Newton iterations | Factorizations | Median wall s (range) | Median CPU s | Peak RSS KiB |
|---|---:|---:|---:|---:|---:|---:|
| Before prediction | 58,469 / 150 | 337,186 | 161,723 | 2.219 (2.084–2.271) | 2.205 | 8,448 |
| Predict initial correction | 58,469 / 150 | 240,945 | 65,482 | 1.517 (1.473–1.635) | 1.505 | 8,448 |

Four alternating pairs, GCC 13.3 default flags on shared Linux x86-64,
with GNU time reporting CPU and RSS for each child. Both builds differed
from the finer Gear result by at most 0.099 fs and 0.087 aC, against
100 fs and 5 aC limits. The [large fabric](../../bench/unfamiliar/README.md#predicting-the-compact-model-correction)
changes the time grid as well as the iteration count.

### Where prediction lost

A long extrapolation can carry a local change of slope far past its
useful range. Testing the same predictor on the four- and twelve-stage
[BSIM4 chains](../../bench/compiler_jit/bsim.py) at `rtol=0.02` and
`atol=2e-5` actually added one Newton iteration to each run. At
`rtol=0.01`, `atol=1e-5`, the savings were two and one iterations.
These experiments used `chain(stages)` with just the indicated tolerance
changes, one cold `--generic` solve per deck. The solver keeps the original
initial guess at relative tolerance 0.01 and above. With the same chain
generator at 1e-5 and 1e-8, iterations fell from 32,673 to 24,140 and
33,075 to 24,515 in that trial. There is no bound on the benefit for
unseen circuits. Continue to refine critical measurements, especially
[regenerative decisions](../../bench/pdk/HELDOUT.md).

## DC continuation on larger circuits

[Generate a reproducer](continuation.py) and send it to a combined build.
Use `adder`, `fin`, `bulk` or `wired`. Add `--transient` after the case
name for the corresponding switching experiment.

```sh
python3 models/mixed/continuation.py fin | out/mirch-models --osdi "$OSDI" -
python3 models/mixed/continuation.py adder --transient | out/mirch-models --osdi "$OSDI" -
```

The regression runs DC at 27 °C. Each row compares two voltages and
the signed current entering the positive supply terminal against ngspice
47. Both use the same device equations. We also check the logic states
within 1 µV of their expected rails and the direction of supply current.
The limits for cross-solver differences are 1 nV and 2 pA.

| Circuit | Bias probes | Result at `ddd5f11` | Current difference at `7634a80` |
|---|---|---|---:|
| `adder` · 16-bit BSIM4 carry chain, 576 FETs | s15, c16 | E_BACKWARD | 1.82 fA |
| `fin` · 32 CMG inverters sharing a 10 Ω rail | n31, n32 | E_CONVERGENCE | 0.075 fA |
| `bulk` · 32 BSIM4 inverters sharing a 10 Ω rail | n31, n32 | Solved | 0.063 fA |
| `wired` · 500 BSIM4 inverters with resistive contacts and 200 Ω links | n499, n500 | E_NONFINITE | 0.81 pA |

Absolute differences are rounded up. All eight voltages agreed within
10 fV in this run. ngspice failed at an intermediate bias on the CMG
chain without help. Its `.nodeset` starts the rail and 32 inverter outputs
at nominal logic levels and releases them before checking the final
solution. Mirch gets no initial guesses from the test. The
[retry and rollback rules](../../tests/dc/README.md#recovering-bias-after-a-failed-shunt-step)
apply even when a Newton correction overflows in the 500-stage chain.

The switching examples preserve short observation windows. A high first
carry at 3 ns does not establish when a 16-bit addition settles. The
`bulk` example reached 3 ns without a 0.6 V rise at the last stage on the
accepted samples. That measurement is incomplete even though the solve
succeeded. The DC checks make no timing or speed claim.

## Temperature sweep

The check sets the native `.temp` directive for each run. All other model
parameters remain fixed. The table shows baseline Mirch crossings in ps
and signed supply integrals over 850 ps in fC. Rising receiver delay
is the difference between the first two crossings.

| °C | mid ↓ | out ↑ | mid ↑ | out ↓ | Bulk charge | Fin charge |
|---:|---:|---:|---:|---:|---:|---:|
| −40 | 180.946 | 204.359 | 550.225 | 578.254 | −9.0222 | −1.8958 |
| 25 | 192.461 | 219.909 | 561.376 | 597.480 | −9.1479 | −1.9102 |
| 27 | 192.822 | 220.877 | 561.720 | 598.697 | −9.1517 | −1.9130 |
| 125 | 211.685 | 270.442 | 579.162 | 672.227 | −9.3267 | −2.0167 |

With the original ngspice 47 truncation control, steps collapsed at
PULSE corners on some builds. On x86-64 Milan, the 50 fs Gear run
stalled at 130 ps at 125 °C and also failed at 25 °C. Reducing the
cap to 25 fs still failed at 125 °C. The check now sets `trtol=100`
on every transient reference. This relaxes the local truncation test
while retaining the original Newton and charge tolerances. Explicit
step caps and mandatory refinement and method comparisons bound the
observed numerical differences. Any failed run fails the check.

Across the four temperatures on two Linux x86-64 hosts, the largest
differences in any crossing and either supply integral were as follows.
The Milan run used Mirch `4ac2b1d`. The `--report` output includes all
three reference measurements and elapsed seconds including deck I/O
and result parsing.

| Comparison | Crossing (fs) | Charge (aC) |
|---|---:|---:|
| Gear 150 vs 50 fs | 0.956 | 0.177 |
| Gear 50 fs vs trapezoidal 25 fs | 0.097 | 0.129 |
| Mirch baseline vs Gear 50 fs | 0.097 | 0.127 |
| Mirch baseline vs trapezoidal 25 fs | 0.011 | 0.015 |

At −40 °C Mirch initially cycled between two
DC estimates about 250 mV apart at the receiver output. Halving a
Newton update when it nearly reverses the preceding voltage step lets
the cold operating point converge in 17 iterations.

## Transient regression history

The first input ramp exposed two numerical problems. At 100 ps an
early trial changed `mid` by 1.38 pV, far below the 10 nV voltage
tolerance. A feedback check rejected it repeatedly. The controller
now tracks recent motion over physical time and allows a driven
quadratic onset. Keep the coupling capacitor in this regression.

A tighter run at `tran.rtol=2e-6 tran.atol=2e-9 tran.maxstep=0.5p` exposed
roundoff in BSIM4 source charge. At the NMOS source contact a residual
charge of order 1e-23 C can result from subtracting charges of order
1e-15 C. When a small Newton correction leaves an apparent imbalance,
the solver uses the sum of absolute terminal charges of that device
to estimate roundoff in the subtraction. It still checks KCL separately
at the rounded endpoint. At 27 °C the regression repeats the 250 fs solve
with a 1 fA additional load on the bulk supply and checks its current difference
at 50 ps to 0.1 aA. This tests a change under fixed bias, with no claim of
absolute current accuracy at that scale.

## Feedback around a resistive rail

The [eight-device regression](reversal.cir) retains the first three stages
of lane 0 from the [mixed fabric](../../bench/unfamiliar/README.md).
The first inverter and the NAND load share a 0.5 Ω bulk rail. The NAND
has one input tied to that rail. The intervening FinFET inverter uses
a separate supply.

```sh
out/mirch-models run models/mixed/reversal.cir --osdi out/models/bsimcmg.osdi
```

At 117 ps the gate reaches 1.146615 V, above the synthetic 0.8 V supply.
Net charge into the positive terminal of Vbulk is +3.269054 fC.
For the same deck, ngspice 47 Gear and trapezoidal integration and
Xyce 7.10.0 with 1, 0.5, 0.2 and 0.1 ps maximum steps gave
1.1466066–1.1466152 V and 3.2690207–3.2690474 fC. The regression allows
20 µV around 1.14661 V and 0.1 aC around 3.26904 fC. The 5,000-step
budget catches a return to the 6,110 steps of `148dd66`. The compact
[gate history](../../tests/transient/README.md#error-controls-and-failure-cases)
in `7f1f4c9` took 3,003 steps with unchanged electrical controls.
