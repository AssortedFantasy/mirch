# Mirch in action

Run the first three experiments from the repository root with the
[offline build](../README.md#try-mirch). The last one downloads a process kit.

- [Find a particular edge a billion cycles into a run](#find-the-billionth-rising-edge)
- [See what a script gets back when a signal misses its deadline](#what-if-the-edge-never-comes)
- [Watch a glitch make the slower transistor look faster](#which-transistor-width-meets-the-deadline)
- [Change the process corner of an ASAP7 inverter](#try-a-process-design-kit)

## Find the billionth rising edge

```sh
make -j4
out/mirch run tests/pulse/billion.cir --explain
```

A [100 MHz pulse train](../tests/pulse/billion.cir) drives an RC filter.
When does the output rise past 500 mV for the billionth time? Look for
`riseN` at **9.9999999912278 s**. Mirch works out how one period changes
the capacitor voltage, [jumps to the right cycle](../tests/pulse/README.md)
and solves for the crossing inside it.

A harder question is when the output **stays** within limits.
Try `out/mirch run tests/settled/startup.cir --explain`. With only 25
steps allowed, it needs to rule out every later violation through cycle
one billion. The [last bad cycle](../tests/settled/README.md) is
340,119,750. A sampled transient can miss a dip between samples, so this
example uses the structure of the pulse train and RC response.

For a different shortcut, [edit one capacitor in a trillion-section AC ladder](../tests/ac/cascade.md).
Mirch combines repeated sections without building the internal nodes.

## What if the edge never comes?

In [this filter](../examples/filter.mi), a 1 V step charges a 1 nF capacitor
through a 1 kΩ resistor. Triple its capacitance without editing the file.

```sh
out/mirch run examples/filter.mi --experiment charge
out/mirch run examples/filter.mi --experiment charge dut.c=3nF
```

The first run gives a 10–90% rise time of **2.197 µs**. The second exits
with status **1**. At the 5 µs deadline the output has only reached
**811.1 mV**. The 90% crossing and rise time are missing. Voltage, charge
and energy are still available. Add `--json` to see both `"solve":"ok"`
and `"status":"incomplete"` along with each measurement’s status.

Inspect the edit, sample the original design, check the new AC response
or estimate the effect of a 1% change in each component.

```sh
out/mirch inspect examples/filter.mi dut.store --experiment charge dut.c=3nF
out/mirch run examples/filter.mi --experiment charge --ask 'mid = at(step.v(out), 2us)'
out/mirch run examples/filter.mi --experiment bandwidth dut.c=3nF
out/mirch sensitivity examples/filter.mi --experiment charge
```

## Which transistor width meets the deadline?

Compare four widths in a [six-stage inverter chain](../examples/cell/chain.cir)
by timing and supply energy. Use Python 3.10+ for `compare`, scripts and tests.

```sh
out/mirch compare examples/cell/chain.cir --vary Mp6.w 1.5u 2u 3u 4u \
  --at-most t50 1.17ns --energy charge Vdd 1aJ
```

With these synthetic models, 3 µm passes by **1.07 ps**. The 4 µm
transistor also passes and costs about 40 aJ more. Add `--model t50 2ps`
to allow 2 ps of model uncertainty. Now the 3 µm result straddles the
limit and there’s [no clear winner](../bench/decision/README.md).

Even a precise crossing can be the wrong event. Try
`python3 bench/session/width.py`. A wider transistor lets a
[62 ps glitch](../bench/session/which_transition.md) through. The first fall
arrives about 2 ns earlier and the intended edge arrives 4.8 ps *later*.

## Try a process design kit

On Linux x86-64 with Git, Python, GNU Make, GCC and G++, these commands
fetch [pinned model sources and a compiler](models.md#build-the-example-once),
build the optional simulator and prepare an editable ASAP7 inverter.

```sh
python3 tools/models.py --fetch -j4
m=out/models/mirch
"$m" pdk init asap7 out/fins --all-corners --build-module --fetch
"$m" --osdi out/fins/process.osdi run out/fins/inverter.mi process.section=ss
```

The delay between the 350 mV crossings of the falling input and rising
output is **40.18 ps** in the slow corner. Try `process.section=ff` for
**28.96 ps**. Try the [extracted multiplexer](../examples/asap7/README.md)
with a 5 ps select plateau and 20 ps ramps. The output crosses 350 mV
in the typical and fast corners, but peaks at just 69 mV in the slow one.

`out/mirch pdk list` shows the supported devices. The [process guide](pdk.md)
covers existing libraries, offline use and selected SKY130, GF180MCU,
ASAP7 and IHP SG13G2 devices. [FreePDK45 and bulk PTM](pdk.md#academic-bulk-models)
require an explicit `--ngspice47` compatibility choice. Review the
[circuit checks](../bench/pdk/CONNECTED.md) and [known limits](integration.md).
Mirch has no signoff qualification.

## Explore further

A few experiments that changed how we think about simulation.

- [An ADC can pass every repeating scan order](../bench/adc/README.md)
  and fail when firmware switches between two of them.
- [A larger eye can leave no safe sampling time](../lab/channel/network.md).
  What did matching a cable stub do to the steady voltage?
- [Two circuits look identical from the supply](../lab/observability/README.md).
  Only one trips an internal detector. What can an external measurement prove?
- [A 1 ns change moves a recovery measurement by 206 µs](../lab/converter/README.md#when-1-ns-moves-the-recovery-window-by-103-cycles).
  The standalone converter experiment found the same sustained settling time in both runs.
- [A tiny current at 400 V](../tests/differential/README.md) exposes a wrong
  decision that survives three rounds of refinement.

See [more experiments](evidence.md), [solver comparisons](core-results.md)
and [how to reproduce the comparisons](references.md).
