# Experimental device laws

Use these explicit cards to test how motion, magnetic saturation, self-heating
or channel charge changes a circuit. Their equations are small enough to
check independently. They have no process calibration. Ordinary capacitors,
inductors, diodes, level-1 MOS, BSIM4 and BSIM-CMG keep their own laws.

```sh
make -s out/mirch
out/mirch run examples/physics/motion.cir
out/mirch run examples/physics/coil.cir
out/mirch run examples/physics/thermal.cir
out/mirch run examples/physics/inverter.cir
out/mirch --inspect examples/physics/inverter.cir
out/mirch sensitivity examples/physics/inverter.cir --json
```

## Five checks by hand

**A biased capacitor stores the integral of its differential capacitance.**
Use `Cprobe p n c0=1p vc1=-.25 vc2=.5` with voltage `V = v(p,n)`.
Here `dQ/dV = c0 (1 + vc1 V + vc2 V²)`. The conserved positive-plate
charge is `Q = c0 V (1 + vc1 V/2 + vc2 V²/3)`. At 2 V the AC slope is
2.5 pF and the charge is 2.83333 pC. The two terminals carry opposite
charges. Reversing the pins changes the sign of the linear correction.
Use farads for positive `c0`, inverse volts for `vc1` and inverse square
volts for `vc2`. Supply at least one voltage coefficient. An omitted
coefficient defaults to zero. To keep capacitance positive at every
bias, require `vc1² < 4 vc2` or both zero. With `.tran init=given`,
`ic` is the initial voltage in the same orientation.

**A clamp supplies charge at fixed voltage.**
In [motion.cir](../examples/physics/motion.cir),
`C1 plate 0 c0=1p c1=2p t0=0 t1=1u` means `Q = C(t) V`. Capacitance
ramps linearly from C0 to C1 between T0 and T1 and holds the endpoint
values outside that interval. Both capacitances must be positive and
`0 <= t0 < t1`. T0 defaults to zero. For `.tran init=given` use `ic`
in volts with the positive pin first.

The 1 V clamp supplies 1 µA during motion. The sign of `i(V1)` is
negative because Mirch measures current entering the positive terminal.
The source delivers 1 pC and 1 pJ. The electric field gains 0.5 pJ.
Prescribed mechanical motion accounts for the remaining 0.5 pJ.
A fixed-C approximation drops the entire current here. The winding and
moving-plate corner tests exercise changes in the slope of a continuous
storage law. Use transient analysis for prescribed motion.

**A coil has a bias-dependent incremental inductance.**
[coil.cir](../examples/physics/coil.cir) uses
`L1 mid 0 l0=10u isat=10m rser=1`. Flux linkage is
`Φ(i) = L0 Isat tanh(i / Isat)` and terminal voltage is
`Rser i + dΦ/dt`. The incremental inductance is
`L0 / cosh²(i / Isat)`. At 10 mA and one million radians per second
the expected impedance is 1 + j4.199743416 Ω. The example uses a 1 A
small-signal excitation. L0 and Isat must be positive, and nonnegative
Rser defaults to zero.

For a winding with measured high-current inductance, specify
`L1 mid 0 l0=10u isat=10m lsat=2u rser=1`. The optional `lsat` is
in henries, in the range `0 <= lsat <= l0`. It defaults to zero.
With `x = i / Isat` and `Lc = L0 − Lsat`, the model gives

```text
Φ(i)   = Lsat i + Lc Isat tanh(x)
dΦ/di  = Lsat + Lc / cosh²(x)
energy = Lsat i²/2 + Lc Isat² [x tanh(x) − log cosh(x)]
```

L0 remains the zero-current slope. Setting Lsat equal to L0 gives
a linear winding. A positive Lsat changes both the flux and the energy
at a fixed current. Edit it with `L1.lsat=2u`. Derivatives for this
field are exposed when it is positive.

The law is single-valued. It omits hysteresis, core loss and remanence.
The transient solvers [difference the tails](../tests/magnetics/README.md#deep-saturation)
of the saturation curve to retain motion even when the absolute fluxes
round to the same value. With zero Lsat the flux is bounded and the
incremental inductance can still underflow. A voltage drive demanding
more than the available volt-seconds has no finite current solution.
Use this law with a DC start and without mutual K coupling.

**A diode heats its own junction.**
In [thermal.cir](../examples/physics/thermal.cir) the model parameter
`rth=250` enables a thermal equation. For voltage V, junction temperature
T in kelvin, `U(T) = kT/q` and temperature rise ΔT above ambient, the
default parameters give

```text
T           = Tambient + ΔT
Is(T)       = Is (T / Tnom)^(Xti / n) exp((Eg / n) (1/U(Tnom) - 1/U(T)))
I           = Is(T) expm1(V / (n U(T)))
Cth dΔT/dt  = V I - ΔT/Rth
Q           = Cj0 V
```

Rth is positive in K/W. Cth in J/K and constant Cj0 in F default to
zero. Defaults are Eg = 1.11 eV, Xti = 3, n = 1, Is = 10⁻¹⁴ A and
Tnom = 27 °C. Each diode has a private state. Probe `v(@Dhot[dt])` for
a rise in kelvin. A 50 mA drive gives approximately 0.742922 V and
9.28652 K, satisfying `ΔT = 250 × 0.05 × V`. Add a
[shared case](#shared-thermal-paths) to transfer heat between devices.
Operating points can lose
stability under positive thermal feedback.

**An inverter moves charge even with insulated gates.**
[inverter.cir](../examples/physics/inverter.cir) uses explicit `.model n ekvn`
and `.model p ekvp` cards. These select an experimental EKV-inspired
planar channel law. SPICE `nmos level=2` remains unsupported. The law
uses bulk-referenced, polarity-normalized voltages and a signed Vto.
The effective threshold magnitude changes by `-tcv (T - Tnom)`, and
Kp scales by `(T / Tnom)^bex`. With gamma, lambda, theta and ucrit zero,
an n-channel device has

```text
qf = log(1 + exp((Vg - Vto - Vs) / (2 U)))
qr = log(1 + exp((Vg - Vto - Vd) / (2 U)))
Id = 2 Kp m (W / L) U² (qf² - qr²)
```

For example, at 27 °C with gate and drain at 1 V, grounded source and
body, Vto = 0.4 V, Kp = 100 µA/V², W/L = 2 and m = 1, expect 36.000057 µA.
The [CLI test](../tests/compiler/check.py) checks this value and its
width derivative using a model imported by a checked `.mi` circuit.

Nonzero gamma adds body effect with surface potential phi. Lambda adds
channel-length modulation and theta reduces mobility. A positive ucrit
in V/m activates a smooth field correction. Applying the entire drain
voltage to this correction produced negative output conductance after
pinch-off and a false inverter operating point. The revised effective
drop uses `2 U ((drive² + 1/16)^(1/4) - 1/2)` with `drive = qf² - qr²`.
The [drain sweep](../tests/compiler/check.cpp) checks the tested bias range.

Cox in F/m² sets the intrinsic charge scale. A Ward–Dutton partition
approaches 40% drain and 60% source in forward saturation. The gate
balances the other three charges. Overlap terms use cgso and cgdo
per width and cgbo per length, plus lumped cgs and cgd per device.
The channel model omits body junctions, leakage through the gate,
breakdown and noise. Use [compact models](models.md) for designs
requiring their process-specific behavior.

## Shared thermal paths

Can a sensor trip **after** its neighbor returns to standby?
[This native deck](../examples/physics/afterglow.cir) pulses a load
diode at 250 mA and watches a separately powered 10 µA sense diode.
They share a case, with no electrical signal from one to the other.

```sh
out/mirch run examples/physics/afterglow.cir
out/mirch run examples/physics/afterglow.cir Ycase.cth=100u
```

| Case heat capacity | Sensor as load returns to 1 µA at 5.01 ms | Minimum | Below 529 mV |
|---|---:|---:|---|
| 20 µJ/K | 529.830 mV | 527.492 mV | 5.527–13.899 ms |
| 100 µJ/K | 532.150 mV | 529.560 mV | No crossing in 25 ms |

The second run exits 1 with a successful solve and two missing events.
The [independent check](../tests/thermal/check.py) eliminates the
electrical unknowns using the inverse diode equation. It integrates the
three thermal states with RK4 at two resolutions, tests the small-signal
transfer and checks the effect of case edits on crossing times.

Try switching the load all the way off. The two added probes below
are one binary64 timestamp apart.

```sh
out/mirch run examples/physics/afterglow.cir idle=0 \
  --ask 'last v(load) at=0.005009999999999999' --ask 'off v(load) at=5.01m'
```

The load voltage drops from about 10.637 mV to zero in this interval.
At the earlier sample, the falling ramp still supplies 21.68 fA.
At `477536e` the step controller kept retrying a rounded endpoint
until `E_STEP`. Mirch now samples consecutive times when a grounded
diode without electrical storage follows an independent current ramp.
Both endpoints still have to pass the circuit equations, and all
thermal error tests apply. A falling 1 mV crossing inside this gap
reports `uncertain_crossing`. A voltage integral requiring this chord
fails with `E_TIME_RESOLUTION`. Adding junction capacitance changes
the physics and restores the ordinary interpolation requirement.


```text
Ycase Dload Dsense rth=100 cth=20u
Yboard Ycase Xother.D1 rth=30
```

A native Y card names one or more self-heating diodes, self-heating
resistors or other cases.
Each child's Rth now conducts to this case. Its previous direct path to
ambient is replaced. For example, a diode with Rth = 40 K/W in the stack
above would see 170 K/W to ambient with the other heat sources off.
Use junction-to-case data for such a diode. A case has its own positive
`rth` in K/W and optional nonnegative `cth` in J/K, default zero.
All devices without a parent conduct to ambient. Each device can have
only one parent and the thermal paths must form trees.

For local rise θ, parent rise θp (zero at ambient) and incoming heat P,
the case sends (θ − θp)/Rth watts to its parent. The remainder of P
changes stored energy Cth θ. Use `v(@Ycase[dt])` to measure θ in K or
`v(@Dload[dt],@Ycase[dt])` for the junction-to-case difference.
Inspect a device to see its parent and use [bias](bias.md) for DC heat flow.
Run `out/mirch inspect examples/physics/afterglow.cir '@Ycase[dt]'`
to see the case capacity, resistance to ambient and connected devices.
An unresolved heat balance reports its residual in watts.
Device names resolve within the enclosing subcircuit, including forward
references. The example parameters are synthetic. Real heat spreading
can have multiple paths and temperature-dependent material properties.

Very small thermal drops can disappear when subtracting two large
reported rises. In a [DC check](../tests/thermal/check.py), a 10 µA
sense diode on a case about 20 K above ambient sees just 49.24 nK
across a 0.01 K/W contact. In an earlier trial, rounding the temperatures
before computing heat flow prevented convergence. The refined bias
path now subtracts them at extended precision, including in `bias`
heat flow reports. Ask for the difference in one probe. Transient
states still use double precision.

## Self-heating resistors

How long would you wait to decide that a thermistor has settled?
Twenty seconds into a [9.6 V test](../examples/physics/thermistor.cir)
the body is 26.36 K above ambient. It crosses 40 K at **39.145 s**.
Dropping the supply to 9.5 V keeps the rise below 24 K.

```sh
out/mirch run examples/physics/thermistor.cir
out/mirch run examples/physics/thermistor.cir supply=9.5
```

On a native R card, `rth` enables self-heating with the same thermal
paths and units as a diode. For example, `Rh h 0 10 rth=10` is a 10 Ω
heater that rises 9 K at 3 V when mounted directly to ambient.
To sense both its own heat and the heater's, attach a negative
temperature coefficient (NTC) thermistor to the same case.

```text
Vh h 0 3
Rh h 0 10 rth=10
Is 0 sensor 10u
Rs sensor 0 10k rth=200 beta=3950 tnom=27
Ycase Rh Rs rth=20 cth=1m
.op
.measure reading v(sensor)
```

At 27 °C expect about 47.49 mV. The resistance printed on the card
applies at `tnom` in °C (default 27). With absolute temperatures in K
and nonnegative `beta` in K (default zero), the resistance at body
temperature T is Rnom exp(β (1/T − 1/Tnom)). Electrical power V²/R
heats the body. See `v(@Rs[dt])` for its rise above ambient.

For an isolated thermistor with ambient equal to Tnom, the steady
voltage squared at rise θ is θ R(Tnom+θ)/Rth. When β > 4 Tnom, the
first maximum occurs at the smaller solution of β θ = (Tnom + θ)².
In the 10 kΩ example with Rth = 1000 K/W, that gives **9.54634 V**.
Just above the maximum, net heating remains small but positive
near the lost equilibrium. The [check](../tests/thermistor/check.py)
integrates time as a function of temperature up to the trip and
compares the crossing and its β derivative with Mirch's transient
and adjoint. At 9.5 V the missing crossing gives a nonzero exit.

The constant-β model is synthetic. Extrapolation to very high
temperatures has no physical guarantee. A failed bias solve alone
does not establish thermal runaway. The transient here assumes an
ambient start and a 1 µs voltage ramp.

## Finding every hot cell

`python3 bench/physics/thermal_array.py` checks 50,000 heaters at 1 mW
each sharing a 0.3 K/W case. Their individual paths add 1–97 mK to
the case's 15 K rise. None exceeds 15.5 K. A fault that increases one
heater's power tenfold puts one over the limit. Restoring its power
and adding a shared 0.5 K/W pad under 1,000 heaters puts all 1,000 over.
The [script](../bench/physics/thermal_array.py) checks each reading
against the sum of power times resistance along that cell's path.

In the first implementation each temperature probe searched the devices for its owner.
Indexing thermal nodes once per batch cut the median cold run from
1.071 s to 0.317 s and the three-case script from 3.293 s to 0.742 s.
Three repeats on a shared Linux host included generation, solving,
JSON decoding and verification. Peak child RSS stayed below 133 MiB,
with no failures and worst error below 2.4 × 10⁻¹⁰ K. This workload
observes every cell. One probe still requires a scan.

## What Mirch compiles

The [device catalog](../src/physics_models.cpp) defines currents and
charges in C++. A card selects a law and supplies numbers. The
[intermediate representation](../src/physics_ir.hpp) records operations
and dependencies for the circuit equations `F(x,t) + dQ(x,t)/dt = 0`.
It differentiates them for Newton matrices, explicit time dependence
and parameter sensitivities. The transient adjoint projects parameter
derivatives at the accepted time grid. Event choices, adaptive step
selection and other fixed inputs appear in the JSON derivative scope.
A sensitivity is local to that solution and event choice.

The [transient plan](../src/compiled_plan.cpp) specializes grounded
or tied pins and disabled model features. It computes terms depending
only on model, geometry or temperature outside Newton iteration.
[Vector kernels](../src/physics_simd.cpp) evaluate groups in tiles of up
to 64 devices. Mirch uses two double-precision lanes on AArch64 with NEON
and detects AVX2 or AVX-512 at runtime on x86-64. Other CPUs use scalar
code. Exponential and logarithmic kernels fall back to the scalar math
library outside their normal range.
Derivatives scatter into preassigned compressed sparse column slots.
The default keeps rail unknowns. Model changes that enable previously
removed terms require a new plan. Batch edits to these laws rebind
the deck. A mixed BSIM4 or OSDI deck retains its compact model evaluator
and uses ordinary assembly.

AC and harmonic balance apply to the time-invariant laws. The RF checks
retain the thermal state and winding current in the full and reduced
systems. [Transmission lines](../tests/line/README.md#bias-dependent-loads)
support these loads in operating point and AC. Delayed transients accept
continuous loads with stationary storage laws, including voltage-dependent
charge. Moving storage and behavioral switching predicates remain unsupported
with delayed lines. The noise command has separate model restrictions. Some constraints
prevent a projected transient or its adjoint. In particular, a moving capacitor clamped by a voltage source
may require a projection at each stage. Check the reported solve and
measurement status before using a result.

## Simultaneous switching loads

[Replay the fanout script](../bench/physics/fanout.py) with two binaries,
one built at `0d0c0a0` and one with the compiled BDF and trapezoidal paths.

```sh
python3 bench/physics/fanout.py --method bdf out/before out/mirch
python3 bench/physics/fanout.py --method trap out/before out/mirch
python3 bench/physics/fanout.py --method sdirk2 out/before out/mirch
```

An ideal supply and input drive 43 triplets of EKV inverters. Each
triplet has loads of 20, 21 and 22 fF. The first response crosses 0.9 V
at 221.47 ps and the last at 225.49 ps. Changing the first load to 22 fF
in the frozen deck should make the crossings coincide. Adding a 44th
triplet to the original deck should scale total supply charge by 44/43
and leave delays unchanged. The script checks these relations and
compares every result between binaries to 30 ppm.

Here are median wall seconds on a shared Ampere VM, one core per run,
GCC 13 at `-O3`, with the original floating-point contraction defaults.
Each process includes generation, parsing, three simulations and JSON
consumption. The two binaries alternated order.

| Method | Repetitions | Before | Compiled plan with NEON |
| --- | ---: | ---: | ---: |
| BDF | 3 | 3.658 | 0.469 |
| Trapezoidal | 2 | 8.282 | 1.051 |
| SDIRK2 | 3 | 11.748 | 10.540 |

SDIRK2 already used compiled plans. BDF and trapezoidal integration
previously set up and evaluated each physics device on every Newton
iteration. A separate five-run comparison with the new BDF plan took
0.504 s with scalar tiles and 0.472 s with NEON. Most of the improvement
comes from reusing the model setup and batching. A replay with contraction
disabled in the new build changed no reported value by more than
8 × 10⁻¹¹ relative to the original binary. The largest child used
13,840 KiB peak RSS in this replay. This is a consistency check for highly
repeated devices. It does not validate EKV against silicon or predict
speed on unrelated device families.

BDF and trapezoidal integration keep the full charge Jacobian. They
apply fixed capacitors, self-inductance and Level 1 overlap capacitance
to state **differences** so small increments survive large DC offsets.
Mutual flux and nonlinear storage remain in the absolute charge vector.
The [mixed storage test](../tests/compiler/check.cpp) checks both
representations, and the [clipped integral](../tests/compiler/check.py)
checks source charge between two points inside steps.

## Cost of an unnecessary ramp

```sh
make -s out/check-compiler out/mirch
out/check-compiler
python3 tests/compiler/check.py out/mirch
python3 bench/physics/run.py --repeats 9
```

The [script](../bench/physics/run.py) drives 128 parallel 1 pF capacitors
through a 1 V ramp. It compares ordinary C with exactly equal C0 and C1.
Each fresh process includes deck generation, parsing, solving and JSON
consumption. The ten-case process also changes a capacitor eight times,
then adds a second rail and a capacitor. Both use `--generic`. Each result
must agree with the integrated plate charge to 10⁻²⁰ C.

One nine-repeat run on a shared Linux host gave these medians in ms.
The original assembly and both specializations used the same solver
snapshot and compiler options.

| Representation | Fresh case | Ten cases | Newton iterations in ten cases |
| --- | ---: | ---: | ---: |
| Ordinary C, paired with final run | 1.65 | 2.33 | 10 |
| Explicit ramp, evaluated at every stage | 2.16 | 7.30 | 850 |
| Equal endpoints with fixed charge stamp | 1.93 | 4.43 | 850 |
| Also using the fixed coefficient in the corner solve | 1.61 | 3.00 | 10 |

All cases passed. Maximum absolute charge error was below 9 × 10⁻²⁵ C
and the largest child RSS including launch was 14.5 MiB. Scheduling
noise is substantial at this scale. The paired ordinary ten-case medians
ranged from 2.33 to 2.70 ms. Equal endpoints prove the capacitance is
constant. A one-ulp difference keeps the moving law. The final script
still rebinds all eight edits, leaving setup cost to attack. These
timings apply only to this fixed-capacitance workload.
