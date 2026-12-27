# How much power returns to the source?

A cable can be lossless and still deliver less power than the source sends.
Put a 1 ns, 75 Ω [line](../tests/ports/line.cir) between two 50 Ω instruments.
Measure reflection and transmission at the same time.

```sh
out/mirch ports tests/ports/line.cir --port tx,0,50 --port rx,0,50 \
    --freq 250Meg --freq 500Meg
```

| Frequency | Reflection S11 | Forward S21 | Reflected power |
|---|---:|---:|---:|
| 250 MHz | 5/13 | −12j/13 | 14.79% |
| 500 MHz | 0 | −1 | 0% |

At a quarter wave the input looks like 75²/50 = 112.5 Ω. At a half wave
the far termination appears directly at the input. Both points conserve
power. If you checked only multiples of 500 MHz, the cable would look
perfectly matched. Change both port references to 75 Ω and try again.

## Read the matrix

Declare each port in order with `--port POS,NEG,Z`. Voltage is positive
from NEG to POS. Current enters the network at POS. Z is a positive real
reference resistance. Ports can share a terminal or have separate returns.
To reverse a port, swap its pins. This reverses the sign of its transmission
terms in both directions. It leaves that port's reflection unchanged.

In JSON, `points[k].s[i][j]` is the **outgoing wave at i for an incident
wave at j**, with all other ports matched. Indices start at zero, so S21 is
`s[1][0]`. Each entry is a pair of real and imaginary parts with exp(+jωt).
The matrix uses power normalization even for unequal reference resistances.
Square the magnitude for a power ratio with one port excited. With
coherent drives, sum the complex waves first.

```python
import json
import subprocess

args = ["out/mirch", "ports", "tests/ports/line.cir",
        "--port", "tx,0,50", "--port", "rx,0,50", "--linear", "1Meg", "1G", "1000"]
sweep = json.loads(subprocess.check_output(args))
worst = max(sweep["points"], key=lambda p: abs(complex(*p["s"][0][0])))
print(worst["hz"], abs(complex(*worst["s"][0][0]))**2)
```

Use the AC frequency in the input, repeat `--freq F` in the order to
return, or select one inclusive grid. `--linear LO HI COUNT` uses equal
frequency steps and `--band LO HI COUNT` uses equal logarithmic steps.
Each grid takes 2 to 1,000,000 points. Keep the full matrix size in mind.
The command buffers the result to avoid reporting a partial sweep on error.

For a [checked input](language.md), spell out the units, for example
`--port dut.in,0,50Ohm --freq 10MHz`. Terminal aliases, `--experiment` and
parameter edits have their usual scope. Native names ignore case. The
command reads the AC circuit and returns the scattering matrix in place of
deck measurements. Remove independent AC excitations. Keep any DC sources
needed to establish bias. A DC voltage source across a port acts as a short
at AC. Include the actual bias network if the signal must see its impedance.

## Exchange a network

```sh
out/mirch ports tests/ports/line.cir --port tx,0,50 --port rx,0,50 \
    --band 1Meg 1G 301 --touchstone >out/line.ts
```

`--touchstone` writes Touchstone 2.0 to standard output. Frequencies
must increase. Keep the port order and polarities with the file. Check
[an asymmetric two-port in scikit-rf](../tests/touchstone/README.md)
to see how a reversed order could go unnoticed on a reciprocal cable.

## What gets solved

For passive RC networks, `stats.method=ac-waves-mesh` means Mirch
included the reference resistors directly in the graph, reused one
elimination per frequency and reconstructed the differential drops.
Run the same command with `--generic` to compare the general solver on the
same network and port order. Compare individual complex entries, especially
the weakest transmission between two ports.
See [the method and its numerical limits](../bench/ports/rc-mesh.md).

The general solver linearizes the original circuit at its own DC operating point.
Only then does it add the reference loads. For incident and outgoing
**voltage** waves a and b at a port, V = a + b and I = (a − b)/Z.
Keeping b as an unknown avoids converting an open-circuit impedance
matrix at a singularity. The solver reuses the factorization between
incident directions, checks each against the original stamps and refines
small residuals before normalizing each wave by √Z.

This is a small-signal calculation. It cannot establish large-signal
stability or guarantee the depth of a cancellation below numerical
resolution. Inspect the [tests](../tests/ports/check.py) for a DC-biased
transistor and a reflection below one unit of roundoff in the incident
voltage. Changing the reference or terminal connections changes the
physical experiment.

[Three-port checks](../bench/ports/README.md) compare all directions
against circuit equations and an independent simulator. The extended
contact sweep also records unresolved cases at extreme impedance ratios.
