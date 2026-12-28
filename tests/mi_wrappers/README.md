# Replay public SKY130 SPICE wrappers

This test targets the checked [component import](../../docs/language.md#call-a-spice-subcircuit)
on top of revision `47fcc29`. Supply a BSIM4-enabled executable, ngspice
47, and the two public source trees. The script reads their original
subcircuits, local model cards and includes. It writes test decks only
in a temporary directory. Use trusted local sources for both simulators.

- [Primitive devices](https://github.com/google/skywater-pdk-libs-sky130_fd_pr/tree/f62031a1be9aefe902d6d54cddd6f59b57627436)
- [High-density cells](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/tree/ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1)

```sh
python3 tests/mi_wrappers/check.py out/mirch
python3 tests/mi_wrappers/sky130.py out/mirch /path/to/ngspice-47 /path/to/pr /path/to/hd
```

The 10 µA current mirror biases the two drains identically. With equal
650 nm widths, KCL and device symmetry predict −10 µA at the copy supply.
Doubling the copy width leaves the reference bias fixed. The current need
not double because the width selects a different fit. The inverter drives
9.52062 fF at 1.8 V. An output rise needs about 17.137 fC just to charge
that load. The supply also drives the transistor charges. A falling output
can return charge to the supply.

At TT and 25 °C the [replay](sky130.py) gave the following results. Current
and charge enter the positive supply terminal. The inverter uses an
88.554833 ps input edge, 0.9 V crossings and a 2 ns integration window.

| Quantity | Checked SPICE import | ngspice 47 |
|---|---:|---:|
| Reference gate | 0.809244543778 V | 0.809244543846 V |
| Matched copy | −10 µA | −10 µA |
| 1.3 µm copy | −17.8775296835 µA | −17.8775296987 µA |
| 1 MHz gain magnitude | 0.487432551 V/V | 0.487432565 V/V |
| 1 MHz output noise | 22.0650847 nV/√Hz | 22.0650853 nV/√Hz |
| Falling output delay | 51.887463 ps | 51.887519 ps |
| Rising output delay | 97.490110 ps | 97.488626 ps |
| Falling output supply charge | +1.023342 fC | +1.023442 fC |
| Rising output supply charge | −20.098660 fC | −20.098696 fC |

The AC and noise tests hold the inverter input at 0.9 V. The noise
comparison takes the square root of the one-sided output PSD and uses
ngspice SPARSE. A KLU trial did not produce a noise trace. Both noise
engines warned about resetting source and drain conductances to 1,000 S.
This is one frequency and bias point, with the same model default in
both engines.

Both transient runs cap steps at 1 ps. Mirch uses relative tolerance
10⁻⁴. The reference uses 10⁻⁷ and the script interpolates crossings
and integrates its accepted output samples by trapezoids. The two
engines share BSIM4 code. Agreement tests scope, scaling, connectivity
and numerical integration. It cannot establish accuracy against silicon.
The offline check separately predicts saturated level-1 currents and
compares a geometry sweep against explicitly selected single-card decks.
