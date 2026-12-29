# Can a loaded sample input reach 990 mV?

A 1 V step through 1 kΩ into 100 pF reaches 993.262 mV after
500 ns. Connecting a 100 kΩ input changes **both** the final voltage
and the time constant. The circuit now misses its target.

```sh
make -sj4
export PYTHONPATH="$PWD/python${PYTHONPATH:+:$PYTHONPATH}"
python3 examples/python/sampler.py
```

| Drive | Sample | Charge delivered by the source | Local slope |
|---:|---:|---:|---:|
| 1 kΩ | 983.753 mV | 102.352 pC | −41.469 µV/Ω |
| 680 Ω | 992.641 mV | 103.560 pC | −16.405 µV/Ω |

The [example](sampler.py) uses a fresh solve to decide on 680 Ω.
Extrapolating the first slope across a 320 Ω edit would overpredict
the sample by 4.38 mV. The [test](../../tests/python/circuit.py) checks
both slopes against the derivative of the Thevenin step. It also checks
that source charge includes the current through the 100 kΩ load.

## Build a circuit

```python
from mirch import Circuit, Differentiable, study

c = (Circuit()
     .voltage("Vref", "ref", 0, 1)
     .resistor("Rdrive", "ref", "pad", 1000)
     .resistor("Rload", "pad", 0, "100k")
     .capacitor("Csample", "pad", 0, "100p", ic=0)
     .tran("500n", init="given", maxstep="2n", rtol=1e-6, atol=1e-9)
     .measure("sample", "v(pad) at=500n"))

print(c.netlist())
with study(c) as base:
    actual = base.edit("Rdrive.r", 680).ask()
    print(actual.value("sample", "V"))

with Differentiable(c, ["Rdrive.r"], {"sample": "V"}) as sim:
    voltage, gradient = sim.value_and_grad([1000])
    print(voltage, gradient[0])
```

- Methods append cards and return the same circuit. Use full instance
  names, node names or integers, and numeric SI values or
  [native expressions](../../docs/native.md). Use
  `c.param("width", "1u")` and `w="{width}"` to tie sizes together.
  Check [which derivative](../../tests/gradients/shared.md) a shared
  parameter requests.
- Choose one analysis with `op()`, `ac(freq)` or `tran(to, **options)`.
  Add named measurements with `measure`. Use
  [study queries](../../docs/stream.md#use-ordinary-python) to get
  device bias, sweep frequency or add probes. For multiple parameters
  or outputs, read the [Jacobian](../../docs/stream.md#read-a-jacobian-from-python).
- `c.write("sample.cir")` creates a new file. `with c.study() as base`
  takes a temporary snapshot of the cards at entry. Use a new study to
  pick up further appends. The first request freezes any included files.
- `Circuit.from_file(path)` uses an existing native or checked `.mi`
  design in place. Relative includes stay relative to the original file.
  Edit it through the design returned by `study`. For example, try
  `Circuit.from_file("examples/filter.mi").study(experiment="bandwidth")`.

## Use device models

```python
from mirch import Circuit

mos = (Circuit().voltage("Vd", "d", 0, 1).voltage("Vg", "g", 0, .8)
       .model("n", "nmos", level=1, vto=.4, kp="200u")
       .mosfet("M1", "d", "g", 0, 0, "n", w="1.5u", l="250n")
       .op().measure("draw", "i(Vd)"))
with mos.study() as base:
    print(base.sensitivity("M1.w").ask().derivative("draw", "M1.w", "A"))
```

Expect −64 A/m. The transistor draws 96 µA in saturation. Increasing
its width makes the current into the positive supply terminal more
negative. For a library, use `include(path, section="tt")` or
`include(path)` for an entire file. Python anchors that path when
the card is added. Supply model options by keyword, using a dictionary
for names like `**{"as": 0}`. Use `temperature(25)` for 25 °C.

## Connect reusable blocks

In a cascade of equal-resistor dividers the second stage loads the first. With a 1 V
drive, the second tap is at `1 / (4 + r1/r2)` volts. Changing just
the second instance from 10 kΩ to 1 kΩ lowers it from 244 to 200 mV.

```python
from mirch import Circuit

half = Circuit().resistor("Ra", "hi", "tap", "{r}").resistor("Rb", "tap", "lo", "{r}")
definition = half.as_subcircuit("half", ["hi", "tap", "lo"], r="1k")
ladder = (Circuit().subcircuit(definition).voltage("V1", "in", 0, 1)
          .instance("X1", ["in", "mid", 0], "half")
          .instance("X2", ["mid", "out", 0], "half", r="10k")
          .op().measure("tap", "v(out)"))
with ladder.study() as design:
    print(design.ask().value("tap", "V"))
    print(design.edit("X2.r", "1k").ask().value("tap", "V"))
```

For a generated subcircuit, pass a complete native definition to
`subcircuit`, then connect each instance in the declared pin order.
For example, with a [channel](channel.py) called `trace`, use
`c.subcircuit(trace.subckt("line")).instance("X1", ["near", "far", 0], "line")`.
Here the three terminals belong to an RLGC ladder. Use absolute paths
for any includes in generated text.

## Check process libraries

With a [model build](../../docs/models.md), the optional
[inverter replay](../../tests/python/compact.py) compares Python wiring
against a [fresh process project](../../docs/pdk.md) at 5, 12 and 3 fF.
It checks both switching times, logic levels and supply charge at each
available corner. Agreement tests the two input paths. Both runs share
the same device equations.

```sh
out/mirch pdk init sky130 out/sky --corner tt --fetch
python3 tests/python/compact.py out/sky
```

You can also pass GF180, FreePDK45 and ASAP7 project directories.
For ASAP7 supply the matching trusted `--asap7-osdi path/to/process.osdi`.

For a library-only ASAP7 project without a module digest, pass
`--asap7-sha256` from the trusted native build manifest alongside
`--asap7-osdi` to [the compact check](../../tests/python/compact.py).
A pin in the project takes precedence.
