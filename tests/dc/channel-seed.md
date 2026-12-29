# Why solve a carry chain from zero?

With 0.7 V at an inverter input, its n-channel network should conduct.
An unloaded chain of such gates gives a cheap prediction for the
voltage at every gate before evaluating a single compact model. A
divider, a latch or an off stack can defeat that argument.

[The initializer](../../src/channel_seed.hpp) works on the external
terminals of BSIM4, CMG and PSP devices with binary drives and ordinary
body ties. It contracts unloaded wires, groups possible channel paths
between rails and walks the gate dependencies in topological order.
Each output must connect to exactly one rail in this switch model.
A tap behind two off devices may be unresolved. Start it one thermal
voltage from its body rail and let Newton determine the leakage balance.
That guess is ineligible to drive a gate.

The trial keeps all physical equations, loads, currents, Jacobian and
acceptance checks. A recoverable failure restores the ordinary starting
vector. Feedback, competing paths, nonbinary sources and requested
initial states stay on their existing paths. Subsequent DC sweep points
still start from the previous bias. The topology test does **not** prove
uniqueness of a nonlinear root. A real power ramp can leave different
charge on a weak stack even when every Boolean output agrees.

## Replay

Run the [topology tests](check.cpp) offline. For electrical checks use the
[ASAP7 RVT design](../../bench/pdk/MULTIPLIER.md) and the
[all-corners kit](../linear/README.md#optional-asap7-adder-replay).

```sh
python3 tools/test.py unit/dc cli/dc
python3 tests/linear/adders.py
run=$(mktemp -d)
python3 bench/pdk/multiplier.py dc --jobs 1 --report "$run/dc.jsonl"
python3 bench/pdk/multiplier.py tran --a 0 --after 255 --b 255 --width 8 \
  --controls trial --emit "$run" --report "$run/tran.jsonl"
MIRCH_THREADS=1 out/mirch --osdi out/process/fins/process.osdi --generic --profile - < "$run/u8-0-255-trial.cir"
```

Compared with `0d0c0a0` on x86-64 with this change alone, three
adder layouts at 8 and 16 bits and three supply resistances took 139
Newton iterations across 18 DC runs, down from 4,180. Each produced
the independently predicted all-zero sum and high carry. The largest
change in the carry readout was 2.23e−16 V or less.

The cold 4×4 multiplier census returned all 256 integer products on
both builds. Child CPU time fell from 109.46 to 5.73 s, Newton
iterations from 96,024 to 3,796 and linear solves from 159,462 to
3,796. The largest pin change was 2.23e−16 V or less. The largest
distance from an ideal rail was 0.200 µV on both builds.

One generic 8×8 launch from 0 × 255 to 255 × 255 took 32.24 s before
and 20.29 s after. Startup alone fell from 11.91 to 0.072 s.
The largest settling-time change was 4.69e−18 s or less and supply
charge changed by 2.55e−20 C or less. These are individual runs on
a shared host. The speedup depends on how difficult the original DC
start was. The initializer does no work on later transient steps.

## When can the carry be right while the solve fails?

Run `python3 tests/linear/adders.py --corners` with the all-corners kit.
This adds three temperatures (−40, 25, 125 °C) and TT, SS and FF for
the three 8-bit layouts with a 1 µΩ supply feed. The script checks
current continuity from battery to meter and compares the voltage
drop with the measured current times resistance. The voltage tolerance
allows four ulps of the supply because a drop can round away entirely.

The initializer alone left the six cold TT and FF cases unresolved,
as on `0d0c0a0`. The correction at a weak internal tap was still
oscillating despite a small residual. With the separate weak-stack
correction and this initializer all 27 passed, requiring 7–18 Newton
iterations each. Meter current ranged from 0.315 to 240 nA.
