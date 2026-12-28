# Independent verification

Run these checks from the repository root with Python 3.10 or later and
assertions enabled. No third-party Python packages are required.

## Calculator and conditional circuits

```sh
python3 tools/test.py cli/calculator
python3 tests/calculator/check.py out/mirch --ngspice "$NGSPICE"
```

The optional second command also compares the shared expressions with
ngspice 47 at a 5.1e-7 relative tolerance for its printed operating points.
The [generator](../../tests/calculator/check.py) computes expected values
directly from the grammar and checks full-precision Mirch results within
2e-14 relative error. Each expression appears bare, quoted and braced in
a global parameter, nested default, instance edit, MOS threshold, source
value and PWL argument. The point count matters even if the first value
is right. The signed and chained powers expose two traps in a Python
oracle. SPICE scalar powers group from the left and take the magnitude
of a parenthesized negative base.

The session check switches two loads, rejects an edit to the retired
branch, edits its replacement and restores the original circuit. With
1 V across each load the source current must equal −1/R amperes. This
exercises actual branch selection after a failed request. The grammar
matrix alone observes elaboration, before any solve.

## Model scope in a mixed library

```sh
python3 tools/test.py cli/model_scope
```

[These checks](../../tests/model_scope/check.py) import two corners of
one library. Several private definitions reuse the global model name.
Two diode-connected transistors biased at 1 V must draw −36 µA and
−32 µA at the sources, then −16 µA and −72 µA after a section swap.
The test compares these predictions with independently named, explicit
cards. It also changes one import at a time, returns to the defaults and
requests strict model-only validation after a mixed import. The strict
request must reject the subcircuits even if the earlier load was cached.

With BSIM4 enabled, the test checks the public family at 999, 1000 and
1001 nm against separately pinned cards. A request for 2100 nm would
match only a private bin and must fail before solving. This establishes
scope and binding for those widths. Both paths use the same transistor
equations.

The optional [public replay](../../tests/model_scope/public.py) needs
BSIM4 and the pinned input caches under `gf180/` and `sky130/`. It does
no downloading. Use the parent of those directories as `--cache`.

```sh
python3 tests/model_scope/public.py out/mirch --cache out/process/cache --show
python3 tests/model_scope/public.py out/mirch --cache out/process/cache --method bdf
python3 tests/model_scope/public.py out/mirch --cache out/process/cache --method trap
python3 tests/model_scope/public.py out/mirch --cache out/process/cache --method sdirk2
```

The mixed libraries include original GF180 `fets_mm` or SkyWater wrapper
files alongside the adapters' deterministic BSIM4 families. Each
`--record` must include the wrappers. Only the global cards should drive
the 5 fF inverter. Compare signed supply current at half-rail input,
1 GHz gain and supply current, both output crossings and supply charge
with strict card-only imports. Swap the NMOS and PMOS sections under
`--reuse`, then undo. This tests the effect of **unused** definitions.
See the [process guide](../../docs/pdk.md) for actual wrapper instances.

The default method, BDF, trapezoidal integration and SDIRK2 each matched
the corresponding strict controls within 1e-10 relative error. With
BDF, typical GF180 drew 25.969 fC and TT SKY130 drew 10.914 fC over
5 ns. Swapping SKY130 TT/SS to SS/TT changed gain from 0.137 to 2.612.

At `5787dac`, `--method auto` failed on SS/TT at 500 ps with a 21.2 pA
body residual against a 5.0 pA limit. TT/TT failed with either input.
Splitting the [body-junction charge integral at zero bias](../../models/bsim4/README.md#at-zero-body-junction-bias)
let both pass under the original limit. Across the six inverters, the
default and BDF now differ by at most 0.035 fs in either crossing and
1.18 aC in supply charge. The strict controls check scope and selection.
Both inputs still share the compact equations and the integrator.

## Replaying a candidate

```sh
python3 bench/verify/check.py
python3 bench/verify/audit.py all --candidate out/mirch --repeats 1 \
    --report out/verify.json --show
```

The first command injects errors into the scoring and reporting code.
The second runs the portable cases. Keep the executable in its own build
directory. `mirch compare` looks for `tools/decision.py` relative to it.
Use `falsify` for the circuit checks alone or `audit` for the timed scripts.
A full replay with [both compact models](../../models/mixed/README.md),
ngspice 47 and Xyce 7.10 uses

```sh
python3 bench/verify/audit.py all --candidate out/mirch-models \
    --osdi "$OSDI" --ngspice "$NGSPICE" --xyce "$XYCE" \
    --moving-cap --sat-inductor --repeats 3 --report out/verify-all.json --show
```

Supply executable paths and a trusted local OSDI module. Use `--bsim4`
for BSIM4 alone. `--osdi` includes both families and the mixed buffer.
`--moving-cap` and `--sat-inductor` exercise the two experimental laws in
the candidate. Omit these flags when auditing older builds. Each path
supplied explicitly is mandatory. A missing executable is an argument
error. A timeout, failed solve, missing reference signal or incomplete
waveform fails the corresponding check and leaves other groups runnable.
Use `--stress-timeout` to change the F1 limit of 120 seconds per run.
The JSON includes SHA-256 hashes of supplied files, the verifier revision,
`skipped` coverage and `unmet` checks. An unmet check gives exit 1.
Hashes detect a changed binary during the run. They do not cover the
libraries loaded by an external wrapper.

## Circuit checks

| Group | What can fail |
| --- | --- |
| F1 | Timing and rail charge on 16 compact inverters with simultaneous or staggered ramps through 100 Ω. |
| F2 | Swapping drain and source in a symmetric pass device that changes conduction direction. |
| F3 | Missing a crosstalk dip on the quiet output of a 64-inverter bank, or disagreeing with the generic solver. |
| F4 | Incorrect private nodes or stale mixed-model AC results after edits and a rejected CMG instance. |
| F5 | Missing a small current pulse at 400 V common mode, or failing an independent charge balance on a diode circuit. |
| F6 | Wrong decisions on a chain, a mixed load edit or a clocked regenerative comparator. The latter requires the correct polarity, kickback and resolution time at both input differences. |
| F7 | Confusing invalid input, absent crossing and failed solves. |
| F8 | A change in diode response after rejected trials, or stale compact-model answers in a batch. |
| F9 | Self-test of the reference calculations only. |
| Moving capacitor | A1–A3 native traces, charge, work, a cyclic pair, near cancellation and nine A6 adjoints. |
| Saturating inductor | Voltage and current drives, including the tight 1e-6 / 1e-9 current-drive case. |

Where available, ngspice checks F1–3 and F6. Xyce also checks F6. Shared
compact equations test integration, wiring and measurement. They provide
limited evidence about the equations themselves. F5 additionally uses a
closed-form level-1 pulse with an exact 16⅔ µA peak magnitude.

For a separate [current-sharing experiment](sharing.md), use
`python3 bench/verify/sharing.py out/mirch --report out/sharing.json`.
A 27-corner AC/DC screen estimates when a pair of self-heating diodes
becomes unstable. Ten startup simulations check whether resistor mismatch
can drive one junction above 350 mA. Use `--zero-start` to replay a
cold-bias failure with zero standby current. The related command
`python3 bench/verify/weak_ac.py out/mirch --report out/weak-ac.json`
checks 32 small-signal cases and reports failed solves separately from
inaccurate successful results. Add `--sensor` for six high-impedance
controls at 1 Hz with and without a diode clamp.
The [independent comparison](sharing.md#independent-solver-comparison)
replays both passive sensor circuits with ngspice and Xyce, then uses a
known contact drop to isolate sensitivity to the circuit formulation.

## Reading the timings

[`benchmark.py`](benchmark.py) interleaves repetitions of the filter and
mixed buffer sweeps and the mesh and bus scripts using a fixed shuffle seed.
Add `--baseline path/to/another/mirch` to compare two builds with the
same features. Each interval includes deck generation where applicable,
process launch, simulation and reading the requested results. External
simulators emit waveforms that Python consumes. Linux runs with GNU
`/usr/bin/time` include launcher overhead and report peak child RSS in KiB.
Other platforms report null RSS. Process startup is cold. Disk caches are
uncontrolled. No simulator speed claim follows from a single shared-host run.

The score is the worst absolute error divided by its budget across outputs
and repetitions. The JSON records the budgets, inputs to scoring, individual
times and the speed/error frontier for points scoring at most one. All
candidate settings must pass. Coarse comparison points above budget are
reported and excluded from the frontier. Missing comparison data fails the
audit. The mixed reference requires the 200 fs and 100 fs ngspice waves
to agree within 0.1 budget. Only the coarser wave enters the ranking.
For the RC step, both external charge integrals use the physical right
limit of −1 mA at startup.

The linear workload scripts time a cold solve, a width sweep and an RC stub
edit with return to baseline. The tighter cold solve estimates sensitivity
to solver settings. The filter and mixed parameter batches run once as
additional checks. Every edited result is compared with a fresh process
outside the timing interval. These comparisons check replay consistency.
The filter also checks every edit against the analytic solution.

## Physics references

```sh
python3 bench/verify/moving_cap_oracle.py --self-test
python3 bench/verify/moving_cap_oracle.py --dump-json out/oracles.json
```

These 13 calculations have no dependency on a Mirch binary. They give expected
values for testing a device implementation separately. Each case records input
parameters, sign conventions in the code and results in SI units.

* A1 and A2 ramp a capacitor from 1 to 2 pF or back under a 1 V clamp in
  1 µs. The forward ramp draws 1 µA. The source delivers 1 pJ, of which
  0.5 pJ increases the stored energy and 0.5 pJ does work on the actuator.
* A3a–c use an integrating factor for a series resistor and a moving capacitor.
  The forward and reverse final voltages are 17/24 and 31/24 V. A4 tests a
  cyclic ramp, A5 parametric amplification and A6 parameter sensitivities.
* B1–3 integrate a saturating inductor in flux coordinates. The magnetic
  energy is the integral of current against flux. Using half the final
  current times flux gives more than 25% error on B1.
* C1 checks a simplified EKV charge-sheet law with Ward–Dutton partitioning.
  It compares analytical Jacobians, complex-step derivatives using an
  independent log-charge inversion, and centered differences at ten biases.
  C2 compares voltage and charge coordinates throughout an inverter transition.
  This model has different equations from BSIM4 and BSIM-CMG.

[`integrators.py`](integrators.py) implements Gauss–Legendre implicit
Runge–Kutta, RK4, quadrature and numerical differentiation. The self-test
checks convergence on a harmonic oscillator as well as circuit invariants.
The reported extrema and linearly interpolated event times depend on sampling.
A small energy residual alone says little about the timing error.

## Checking a trace

```sh
printf 'time,v(out),i(Vsrc)\n0,1,-1e-6\n1e-6,1,-1e-6\n' > out/clamp.csv
python3 bench/verify/moving_cap_oracle.py --check-trace A1_clamped_ramp_forward \
    out/clamp.csv --vcol 'v(out)' --icol 'i(Vsrc)'
```

Use the case names in the JSON dump. Supply strictly increasing seconds in the
first column, from zero through the specified stop, and finite SI signals.
Use the right limit at startup and the left limit at stop for the clamp.
A1–4 check capacitor voltage, source current entering its positive terminal,
charge and energy. A5 and B3 use capacitor voltage and loop current in the
direction given by the ODE. B1 and B2 take only `--icol` for inductor current.
C2 uses output voltage and current into the Vdd source. The checks cover the
metrics in the returned JSON. Include the corners and refine the grid to check
trapezoidal integration and crossing errors. A6 and C1 have no transient trace.
A measurement outside tolerance gives exit 1. Invalid input gives exit 2.

## Native capacitor motion

`--moving-cap` runs A1–A3c and checks both native meters and trace
integrals. Two positive ramps on disjoint intervals realize an A4 variant
that cycles between 2.5 and 3.5 pF. Shifting 0.5 pF of fixed capacitance
between the components must preserve the solution. Two opposed ramps
under a clamp test a different limit. Their microampere currents cancel.
A one-part-in-a-billion endpoint edit leaves a signed 1 fA residual, which
must agree within 0.1 aA. For A6, [the script](storage.py) converts
complex-step derivatives with respect to initial capacitance and change to
derivatives with respect to the two endpoint capacitances.

## Nonlinear inductor

For a candidate that implements the experimental `l0`, `isat` and `rser`
inductor model, run

```sh
python3 bench/verify/inductor.py out/mirch
python3 bench/verify/inductor.py out/mirch --current-drive
python3 bench/verify/inductor.py out/mirch --current-drive --rtol 1e-4
```

The first command drives a series winding with finite voltage ramps through a
reversal. The script integrates flux with Gauss–Legendre stages, checks against
RK4 in current coordinates and measures current, zero crossing, charge and
stored magnetic energy from the candidate. The energy integral subtracts
resistive loss from winding input power. Tighten the grid if the trapezoidal
quadrature dominates.

The remaining commands prescribe current directly. This makes the voltage
jump at the reversal. The exact answer away from jumps is
`v = R*i + L0*sech²(i/Isat)*di/dt`. This case stresses the handling of ideal
current constraints. In early builds changing the relative tolerance from
1e-3 to 1e-4 could turn a completed run into a step failure just after 100 ns.
