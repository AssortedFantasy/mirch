# What changes when I edit one part?

The `.mi` language trial gives each physical part a name, even when two
parts use the same definition. The examples below test shared geometry,
independent state and imported process libraries. Run the following commands
after [building Mirch](../../README.md).

## Changing a design parameter or one transistor

[The mirror](mirror.mi) passes one width parameter to two MOS devices.
The 10 µA bias source sets the gate voltage of the diode-connected device.
An ideal follower and an adjustable voltage source set the second drain's
voltage. The current probe faces the load and reads negative for delivered
current.

```sh
out/mirch run tests/mi_device/mirror.mi
out/mirch run tests/mi_device/mirror.mi dut.width=2um
out/mirch run tests/mi_device/mirror.mi dut.copy.w=2um
out/mirch inspect tests/mi_device/mirror.mi dut.copy
```

| Change | Gate bias | Current into offset source |
| --- | ---: | ---: |
| Original | 582.63 mV | −10 µA |
| Both widths doubled | 543.85 mV | −10 µA |
| Copy width doubled | 582.63 mV | −20 µA |

There are three distinct edits here. `dut.width` is public on the Mirror
component. `dut.copy.w` sets a single physical geometry and replaces that
transistor's dependency on the parameter. `nch.kp` changes the common
model. Always specify the unit, for example `'nch.kp=250[uA/V^2]'`.

The example uses the level 1 channel equation with zero body bias. For
the tested biases both channels are saturated. At equal bias the gate and
channel length terms cancel, leaving the current ratio equal to the width
ratio. Try `offset.value=10mV`. Multiply the width ratio by
`(1 + λ Vout)/(1 + λ Vin)` to account for the drain bias change. This
check assumes matched model parameters and equal lengths.

## Same components, different histories

[Three capacitors](states.mi) start at 0, 0.25 and 1.25 V. An ideal
1 V source charges the first two through equal resistors. The third
capacitor returns charge to the supply. All three cells have the same
geometry and drive.

```sh
out/mirch run tests/mi_device/states.mi
out/mirch run tests/mi_device/states.mi 'bank[1].resistance=2kOhm'
out/mirch inspect tests/mi_device/states.mi 'bank[1].store' 'bank[1].store.value=2nF'
```

At 1 µs, the first cell reaches 0.63212 V and the middle cell reaches
0.72409 V. Doubling only the middle resistance leaves that cell at
0.54510 V, below the first. The [checks](check.cpp) verify the order
reversal, the middle crossing and the source charge against the negative
sum of the three changes in capacitor charge. They also exercise width
overrides, case-sensitive paths, declaration order changes and attempts
to wire a private node through another instance.

## Importing a model and editing its geometry

[One transistor and a diode](bias.mi) import the [same library](cards/bias.cir).
The library owns the threshold parameter. The caller owns the channel width.
A bias of 700 mV on the gate and 500 mV on the drain puts this level 1
channel in saturation. The drain source supplies 18.36 µA to the channel
and about 0.791 µA to the diode. Doubling the width doubles only the
channel contribution.

```sh
out/mirch run tests/mi_device/bias.mi
out/mirch run tests/mi_device/bias.mi dut.width=4um
out/mirch inspect tests/mi_device/bias.mi dut.channel
```

The [checked buffer](buffer.mi) uses a [combined build](../../docs/models.md)
with BSIM4 and BSIM-CMG. Both supplies, the shared internal signal and
the output have separate observations. These model settings add ten
internal voltage unknowns to the circuit. The [paired test](models.py)
compares both rail charges, four crossings and both quadratures of all
four AC observations with the [native circuit](../../models/mixed/buffer.cir).
It checks that a failed geometry edit cannot alter the next run. Both
front ends use the same device equations, so matching results establish
binding consistency.

```sh
out/models/mirch run tests/mi_device/buffer.mi --experiment switching dut.fins=7
out/models/mirch inspect tests/mi_device/buffer.mi dut.bn --experiment response
python3 tests/mi_device/models.py out/models/mirch
```

| Model | Checked geometry |
| --- | --- |
| Level 1 MOS | Positive lengths `w`, `l` |
| BSIM4 | Same lengths, with total drawn width `w` used for bin selection |
| BSIM4 optional | Positive integer `nf`, positive multiplier `m`, nonnegative squares `nrd`, `nrs` |
| BSIM4 optional | Nonnegative areas `ad`, `as` and distances `pd`, `ps`, `sa`, `sb`, `sc`, `sd` |
| BSIM-CMG | Positive length `l` and positive dimensionless `nfin` |

Omitted optional fields retain their evaluator defaults. Spell out zero
area as `0[m^2]`. Naming a BSIM4 family requests fresh bin selection after
a geometry edit. Naming the selected numbered card explicitly fixes that
model, even when a later edit changes the size. The [SKY130 NAND
study](../../examples/mi/sky130/README.md) shows where the boundary matters.

## Binding rules under trial

- Declare local nodes with `net`. Ground is `0`. Supply a quantity such as
  `0V` for a physical value. Use names for ports on components and
  transistors. Two-terminal constructors accept positive node, negative
  node and value in that order.
- A component sees its parameters, private names and shared program
  declarations. An experiment passes local quantities explicitly. Probe
  a private node or terminal by its qualified name, such as
  `step.v(bank[1].store.p)`. A physical connection must use a declared port.
- An array of length N has separate physical paths from `[0]` through
  `[N−1]`, even for N = 1. The current trial lowers up to one million
  occurrences into flat solver storage and supports up to 64 nested
  component calls. Caller paths remain stable when solver numbering changes.
  Omitting the index or addressing a missing element reports the array
  declaration and valid index range. An edit always needs an exact path.
- [Elaboration](../../src/mi_elaborate.cpp) retains source locations,
  terminal aliases and effective parameter dependencies alongside the
  solver circuit. Rebinding the same parsed program starts from the
  declared values. `make out/check-mi_device && out/check-mi_device`
  runs the checks from the repository root.
