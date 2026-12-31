# Find a bias fault

A [two-transistor mirror](../tests/bias/mirror.cir) has a 90 µA reference.
Its output transistor carries just 50 µA. Compare the devices and change
one load without editing the deck.

```sh
out/mirch bias tests/bias/mirror.cir
out/mirch bias tests/bias/mirror.cir Mout
out/mirch bias tests/bias/mirror.cir Mout Rload.r=5k
out/mirch bias tests/bias/mirror.cir Mout --json | jq '.devices.Mout | [.region,.vds,.terminals.d.i]'
```

| Load | Vgs | Vds | Vdsat | Id | gm | Level 1 region |
|---|---|---|---|---|---|---|
| 20 kΩ | 1 V | 0.20 V | 0.60 V | 50 µA | 100 µS | triode |
| 5 kΩ | 1 V | 0.75 V | 0.60 V | 90 µA | 300 µS | saturation |

At 90 µA the 20 kΩ load alone would need 1.8 V from a 1.2 V supply.
Reducing the load leaves enough voltage for saturation. This example
uses a synthetic square-law model with zero channel-length modulation.

For [weak CMG 107 and PSP stacks](history/dc.md#when-a-weak-cmg-stack-jitters-at-equilibrium),
a bias report can flag an alternating Newton correction above the usual
voltage limit. JSON reports its largest accepted magnitude in
`stats.dc_stack_update_V`. KCL still passed. Treat small differences
between these voltages with care, especially near a switching threshold.

## Check drain headroom behind the contacts

In this [BSIM-CMG 111 example](../tests/bias/headroom.cir), the drain
supply is 135 mV. The model reports a saturation voltage of 110.68 mV.
Does the transistor have 24 mV to spare?

```sh
# After the optional compact model build
out/mirch bias tests/bias/headroom.cir M1
out/mirch bias tests/bias/headroom.cir M1 Vd.dc=.16
```

| Supply | Intrinsic Vds | Vdsat | Saturation margin |
|---|---|---|---|
| 135 mV | 97.92 mV | 110.68 mV | −12.76 mV |
| 160 mV | 120.39 mV | 110.45 mV | +9.94 mV |

The source and drain contacts together drop 37 mV at the first bias.
They also reduce the transconductance seen by the circuit from the
model's 362 µS (`opvars.gm`) to 286 µS (`gm`). M2 swaps drain and
source. Its external drain current changes sign while `opvars.ids`
stays positive. Use `terminals.d.i` for current drawn at the drain.

## Use the drain current in a sweep

```sh
out/mirch tests/bias/mirror.cir --ask 'load i(Mout)'
out/mirch tests/bias/mirror.cir --ask 'load i(Mout)' Rload.r=5k
```

In an operating point, `i(Mout)` reads the same signed external drain
current as `terminals.d.i`. This uses the solved device and all its private
voltages. It adds no unknowns. Reversing the intrinsic channel leaves
the external pin convention unchanged. A PMOS supplying a load usually
has **negative** drain current.

The [orientation tests](../tests/drain/check.py) swap the card pins
at fixed external bias. A level-1 NMOS goes from +72 µA to −72 µA.
The [optional compact checks](../tests/bias/compact.py) compare BSIM4
and BSIM-CMG against independent ngspice drain drives, including
a reversed hot PMOS with contacts.

## Measure displacement current

```sh
python3 tests/drain/check.py out/mirch
# With both optional model families
python3 tests/drain/compact.py out/mirch
```

A transistor can draw current while its channel is off. Hold the
drain voltage fixed and ramp the gate by 0.8 V in 100 ps.
With 10 fF between gate and drain, `i(M1)` starts at −80 µA on
the ramp. The first 40 ps transfer −3.2 fC. The
[analytic check](../tests/drain/check.py) also drives the gate with
a 1 V phasor at 10 GHz. The drain current's imaginary part is
−628.32 µA. Short gate to drain and that component disappears,
even though the shared supply still charges the gate-source capacitor.

In AC the probe uses the drain row of `dF/dx + jω dQ/dx` at bias.
With SDIRK2 it evaluates terminal conduction and charge at both
accepted stages. The rate of charge uses the same
stage coefficients as the solver. A complete step integrates
conduction with those weights and adds the change in drain charge.
Clipped intervals interpolate the endpoint currents. A sample exactly
at a ramp corner uses the arriving value, with DC conduction at zero.
The departing displacement current is extrapolated from the two stages.

BDF differentiates terminal charge using the accepted order and actual
step spacing. Trapezoidal integration uses twice the charge change per
second minus the previous displacement current. After a source corner,
both restart with backward Euler. The first accepted secant estimates
the departing displacement. Point readings interpolate the accepted
terminal currents. Integrals and averages use Gaussian quadrature of
conduction plus the change in charge, evaluating the model at the dense
voltage on each clipped boundary. Rejected steps contribute neither
history nor charge.

A compact MOS test fixture can impose every voltage with independent
sources, leaving no free storage state. For fixed R/C and DC, PWL or
PULSE drives, the drain probe and a series ammeter then use the same
instantaneous displacement current `(dQ/dV) V′`. The solved voltage
slopes include floating voltage drives. SDIRK2 and BDF require fixed
drain-to-source voltage for this projection. Trapezoidal integration
also accepts moving drain bias. A private gate, source, drain or body
node disqualifies this shortcut. Whole steps still integrate the actual
change in terminal charge.

All three methods require a DC bias start without delayed lines for
these probes. Feedback switches and guarded sources use SDIRK2. An
instantaneous change to a gate without storage can change conduction
immediately. The last sample before the event and the first sample
after it retain their separate currents. Automatic selection still applies.
The probe adds no electrical unknowns. BDF and trapezoidal integration
can refine steps to resolve measured conduction. Refine the maximum
step and tolerances for narrow peaks or small differences between
currents. The
[compact checks](../tests/drain/compact.py) compare both polarities
against a 0 V ammeter in series with the external drain. They cover
BSIM4 and CMG 111, including internal contacts, and check that adding
the direct probe preserves the number of steps, unknowns and factors
on these decks at `rtol=1e-5`. Without projection, the BSIM4 ammeter
control exhausted time resolution during the gate ramp. At 170 ps,
superposing DC conduction with the displacement current inferred from
AC predicts −8.924763 µA for NMOS and +8.924763 µA for PMOS. The
interpolated values agree within 0.1 nA.

## Scope

`mirch bias DECK [DEVICE] [NAME=VALUE ...] [--json]` solves one DC
equilibrium. With no device name it shows **all node voltages and
devices**, including ground. A device name selects just that part and its
nodes. Use qualified instance paths in a hierarchy. [Checked
designs](language.md) use case-sensitive names and support
`--experiment NAME`. [Native](native.md) names match case-insensitively.
Use `-` for standard input. The [compact build](models.md) accepts a
trusted `--osdi FILE` before the command or among its arguments.

The deck still needs a valid analysis. Bias freezes sources and
time-varying storage at time zero, ignores transient initial conditions
and solves independently of the deck's measurement list. This can give
a different state from the first sample of a discharged or precharged
transient. A DC root alone establishes neither stability nor uniqueness.
Distributed AC cascades have no DC readout. A failed solve or unsupported
model exits nonzero with a diagnostic and no partial device list.

## Signs and units

JSON preserves double precision. `nodes` maps names to volts.
When a [small drop needs extra precision](history/dc.md#small-voltage-drops-on-high-rails),
the solver keeps those bits for terminal currents and voltage differences.
Subtracting separately reported node voltages can lose the drop.
`devices` maps instance names to the following data.

- `terminals` maps each pin to its `node`, voltage `v` in V, DC current
  `i` in A and stored electrical charge `q` in C. Current is **positive
  into that pin**. A supply delivering power typically has negative
  `terminals.p.i`. A capacitor carries zero DC current even when charged.
  T lines report currents at both ports and omit distributed charge.
- Pins use `p,n`, with `cp,cn` for control inputs. T uses `p1,n1,p2,n2`.
  MOS uses `d,g,s,b` and BJT uses `c,b,e,s` with substrate last.
  Voltage drops use first pin minus second, including on PMOS and PNP.
  For ordinary two-terminal parts `v` is the drop. `v2` is the drop at a
  control input or the far port.
- `internal` maps private electrical nodes to volts and coulombs. Include
  these nodes when summing charge. A resistive contact can carry current
  while its charge sits entirely on the far side of the resistor. BJT
  series resistors are included with the transistor. For a self-heating
  diode, resistor or [shared case](physics-ir.md#shared-thermal-paths), `rise` and
  `sink_rise` are local and parent rises in K above `temp_c`, the ambient
  in °C. `heat` in W flows toward the parent through the part's Rth.
  For a [thermal resistor](physics-ir.md#self-heating-resistors), `resistance`
  in Ω uses the solved body temperature, including at zero current.
  A [parallel block](../tests/parser/README.md) reports aggregate flows
  for the represented copies.
- MOS `w,l` are metres. CMG uses `nfin` and `l`. `m`, `nf` and bipolar
  `area` are dimensionless multipliers or counts. The type gives polarity.
  Level 1 reports the active-end threshold `vth`, overdrive and saturation
  voltage in n-channel coordinates, accounting for body bias and reversal.
  Its `region` follows the exact branch of the level 1 law.
- BSIM4, BSIM-CMG 107 and 111, and PSP103VA report `vth`, `vdsat` and
  `intrinsic_vds` in n-channel coordinates. For a normally oriented
  PMOS, `vds` is negative and `intrinsic_vds` is positive. The latter includes contact drops and
  changes sign on reversal. `saturation_margin` is
  `abs(intrinsic_vds) - vdsat`. A negative value means insufficient
  intrinsic drain voltage to meet this criterion. Smooth compact laws
  get no discrete region label. The EKV-like law omits threshold and
  saturation voltages.
- On CMG and PSP MOS cards, `opvars` preserves the module's own signs for
  `vth`, `vdssat` (PSP `vdss`) in V, `ids` in A, and `gm`, `gds`,
  `gmbs` (PSP `gmb`) in S. These model variables can exclude leakage
  and use an internally reversed channel. A PMOS threshold can be
  negative in CMG and positive in PSP. Missing or nonfinite outputs are
  omitted. Arbitrary OSDI N devices have no assumed MOS conventions.
- CMG and PSP `qd,qg,qs,qb` in C sum the actual charge rows for each
  electrode, including its private contacts. Use these **or** the
  individual pin and internal charges to check conservation. CMG's raw
  QB can be nonzero even with the bulk path disabled. Mirch omits the
  four sums if a charged auxiliary row has no electrode assignment.
- Conductances use S. MOS `gm,gds,gmb` are the signed derivatives of
  **external drain current** with respect to gate, drain and body
  voltage. `gm_over_id` in 1/V is omitted at zero drain current. BJT
  `gm,go` are collector current derivatives with respect to base and
  collector voltage. Other external terminal voltages stay fixed.
  Tied and grounded pins stay independent for these local derivatives.
  MOS `cgs,cgd` in F are the negatives of the low-frequency gate
  admittance coefficients for source and drain drive.

## How to check it

[Readout](../src/bias.cpp) evaluates the device at the converged bias,
assigning a distinct local row to every pin before any circuit-level
summation. To include contact networks, it eliminates internal rows of
the local admittance matrix `G + s C` through first order in `s` using
the same checked linear solver as DC. The conductances come from the
constant term and the capacitances from the linear term.

`python3 tests/bias/check.py out/mirch` checks current and charge
conservation, reversal, body and gate ties, external BJT derivatives by
fresh solves, typed names and failures. [Compact
checks](../tests/bias/compact.py) run under `make check-models`. They
compare DC currents, intrinsic voltages, model outputs and 1 kHz
small-signal slopes against ngspice 47 with independently driven pins.
Both simulators use the same compact models. A separate check recovers
Cgd from two fresh DC charge measurements on the headroom circuit.

To include both orientations and polarities of the public ASAP7 and
SG13G2 cards, pass the two [prepared process directories](pdk.md#use-the-corresponding-compiled-model)
with `process.osdi`. Prepare ASAP7 with `--all-corners` and SG13G2
at its default corner.

```sh
python3 tests/bias/compact.py out/mirch out/models/ng/bsimcmg.osdi \
  out/references/bin/ngspice-47 out/fins out/low-voltage
```
