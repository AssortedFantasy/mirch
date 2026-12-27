# Starting a latch from either state

The [bipolar latch](bipolar.cir) has two cross-coupled transistors with
junction capacitances, diffusion charge and base series resistance. The
same circuit retains opposite bits after temporary clamps are removed.
Run from the project root.

```sh
out/mirch run tests/prebias/bipolar.cir
out/mirch run tests/prebias/bipolar.cir q0=.1 qb0=1.8
python3 tests/prebias/check.py out/mirch
```

For the first case, both clamps sink current. At time zero the load
resistors together draw (2 − 1.8 + 2 − 0.1) V / 1 kΩ = 2.1 mA. At the
end of the 1 ns release, the differential voltage is about 1.806 V. By
100 ns it reaches 1.841 V. Swapping the clamp voltages reverses the sign.

## What is held fixed?

The [native](../../docs/native.md) and [checked](../../docs/language.md)
inputs select the same procedure. A private circuit copy adds an ideal
voltage source to ground at each clamped node for **one DC solve**. All
other unknowns, including private device variables and inductor currents,
are solved at that bias. Each temporary source then becomes a current
source from that node to ground. For signed DC branch current I and
duration T, its current is I × max(1 − t/T, 0). This substitution preserves
every original KCL row at time zero. Integrating from the same state
preserves model charge and avoids a second equilibrium search that could
select a different bit. The general transient solver lands on the ramp end.

The ramp is an explicit stimulus delivering signed charge I × T/2 to
ground. It can change which bit wins. Include its time when interpreting
measurements. The supply integral omits energy supplied by the clamps.
The voltage targets and ramp duration appear in `inspect` and `--record`,
and successful runs also report the DC clamp currents in `stats.prebias`.
The trace keeps the original unknowns.

The [base checks](check.py) also use a 1 kΩ resistor and 1 nF capacitor
in parallel. Clamping to 1 V requires −1 mA. With T = RC, in units of
volts and u = t/T the response is 2 − u − exp(−u) during release and
(1 − exp(−1)) exp(1 − u) afterwards. A separate ramp checks the original
time axis. Batch tests edit the bias and restore it in both input formats.

## Compact models without external capacitors

The [checked latch](latch.mi) uses either BSIM4 or BSIM-CMG with
resistive contacts. Its four devices provide all the charge. Change
`initial` between 620 mV and 180 mV to exchange the two clamp voltages.
With the [combined model build](../../docs/models.md), try both families.

For the external comparisons, follow the [reference setup](../../docs/references.md).

```sh
out/models/mirch run tests/prebias/latch.mi --experiment bulk
out/models/mirch run tests/prebias/latch.mi --experiment fin initial=180mV
out/models/mirch run tests/prebias/ring.cir
python3 tests/prebias/compact.py out/models/bin/solver out/models/bsimcmg.osdi \
    out/references/bin/ngspice-47 --report
```

With the synthetic cards and startup implementation at `883b1a8`, a
5 ps current release produced these differential voltages. Both cases
began at ±440 mV. Reducing maxstep from 1 ps to 0.5 ps and rtol from
0.001 to 0.00001 changed the release voltage by less than 8 µV.

| Model | At 5 ps | At 500 ps |
|---|---:|---:|
| BSIM4 | ±443.795 mV | ±799.919 mV |
| BSIM-CMG | ±757.373 mV | ±800.000 mV |

The [three-stage BSIM4 ring](ring.cir) clamps just one node to 800 mV.
The [independent check](compact.py) first runs ngspice 47 at DC with
that ideal source. It uses ngspice's own signed clamp current to drive a
second netlist with a linear current ramp to zero in 5 ps. It verifies the
initial voltage and reads binary samples with a maximum step of 0.1 ps.
The two simulators share the BSIM4 equations. This comparison checks
the preparation, release, integration and measurements.

| Quantity | Mirch, 1 ps maxstep | Mirch, 0.5 ps maxstep | ngspice 47 |
|---|---:|---:|---:|
| Initial clamp current (µA) | −90.915023 | −90.915023 | −90.915023 |
| First fall through 400 mV (ps) | 78.001152 | 78.001163 | 78.001168 |
| First rise (ps) | 619.614726 | 619.614199 | 619.614174 |
| Second rise (ps) | 1698.767040 | 1698.765450 | 1698.765371 |
| Supply branch integral over 2 ns (fC) | −94.783207 | −94.783199 | −94.783110 |

Use `--report` for full precision. The regression budgets are 1 pA on the
initial current, 0.1 ps per crossing and 0.02 fC for supply charge. The
short run checks startup and early cycles. It establishes no steady-state
frequency or long-term phase guarantee.

## Limits

Each clamp requires a distinct non-ground node. An ideal source already
fixing its voltage causes either conflicting voltages or an indeterminate
current split. A node with only a current source can admit the clamped
solve and still fail at release. DC convergence alone cannot certify
uniqueness, noise-driven startup or long-term stability. Vary the bias,
ramp duration, timestep and tolerances before relying on a close decision.

Use explicit instances with this mode. Transmission lines, synchronized
`.parallel` groups, explicit capacitor or inductor ICs, race refinement,
skew and sensitivity analysis do not support prebias. Sensitivities would
need derivatives of the temporary currents through the clamped solve.
