# Which SKY130 NAND input should get the late signal?

To import other HD cells, [select them by name](../../../docs/pdk.md#keep-the-body-terminals-on-sky130-hd).
A [two-supply example](shift.md) exercises the original well connections.

At a 100 ps input ramp, **pin A wins** in all three process corners. With
a 300 ps ramp, pin B wins in the typical and slow corners. Even the
receiver threshold changes the answer.

The [checked circuit](nand.mi) connects the four transistors of
`sky130_fd_sc_hd__nand2_1` to an ideal 1.8 V supply and a 10 fF load.
One input stays high. The other rises linearly from 0 V to 1.8 V.
Each experiment starts from its own DC solution at 27 °C. Delay runs
from the input midpoint to the falling output crossing at 0.9 V.

| Process | Full input ramp | A late | B late | B − A | Spread of B − A |
|---|---:|---:|---:|---:|---:|
| Typical | 100 ps | 74.6697 ps | 76.4361 ps | +1.7664 ps | 32.42 fs |
| Typical | 300 ps | 112.0921 ps | 109.4572 ps | −2.6348 ps | 0.53 fs |
| Slow | 100 ps | 105.0873 ps | 107.7629 ps | +2.6756 ps | 25.82 fs |
| Slow | 300 ps | 153.9470 ps | 150.6703 ps | −3.2767 ps | 8.06 fs |
| Fast | 100 ps | 56.9005 ps | 59.1196 ps | +2.2191 ps | 6.38 fs |
| Fast | 300 ps | 77.9451 ps | 79.2393 ps | +1.2942 ps | 0.49 fs |

The table uses refined Mirch measurements. Spread is the range of the
signed difference across two Mirch runs and two ngspice runs. It measures
observed numerical sensitivity. Shared BSIM4 equations can hide a common
model error.

## Change the question

In the typical 300 ps experiment, A reaches 80% of the supply first.
B then takes 78.413 ps to fall from 80% to 20%, compared with 86.457 ps
for A. That difference reverses the lead.

| Receiver threshold | A late | B late |
|---|---:|---:|
| 1.44 V | 64.898 ps | 68.689 ps |
| 0.90 V | 112.092 ps | 109.457 ps |
| 0.36 V | 151.355 ps | 147.102 ps |

The `stored` observation exposes the internal NMOS stack. When B is high,
the lower transistor holds the stack near ground. When A is high, the
upper transistor connects it to the initially high output and the stack
starts near 1.414 V. Those initial voltages are the same for both input
ramps. They cannot predict the winning pin by themselves.

The `energy` reading covers the supply source over the entire 10 ns
experiment. A negative value indicates energy returned to that source.
This single falling edge starts with a charged output. The separate
input source and the preceding output charge cycle have their own energy
costs.

## Which receiver reverses the decision?

[Compare the entire interval between 20% and 80% of the rail](../../../bench/decision/threshold.md).
At a 100 ps ramp A was faster throughout all 36 waveform pairs. At
300 ps the choice depended on the process corner and temperature across
the whole interval. The comparison keeps the two waveform resolutions
separate. To try a single cold run with the deck prepared below, use
`out/models/mirch run "$deck" --experiment late_B ramp=300ps step.temperature=233.15K`.

## Reproduce and edit

Use Python 3.10+ and a [BSIM4-enabled Mirch](../../../docs/models.md).
The commands below use the combined example executable. The standalone
`out/mirch-bsim4` works too. Supply ngspice 47 with KLU for the raw
foundry comparison. Only the explicit fetch accesses the network.

```sh
cache=$(mktemp -d)
python3 bench/pdk/sky130.py fetch "$cache"
python3 examples/mi/sky130/study.py "$cache" "$cache/study" \
    --mirch out/models/mirch --ngspice "$NGSPICE"
deck="$cache/study/tt/nand.mi"
out/models/mirch inspect "$deck" dut.upper --experiment late_A
for pin in late_A late_B
do
    out/models/mirch run "$deck" --experiment "$pin" ramp=300ps threshold=1.44V
    out/models/mirch run "$deck" --experiment "$pin" ramp=300ps threshold=900mV
done
```

An existing [verified PDK cache](../../../bench/pdk/README.md) works
without the fetch. Choose a fresh output directory to preserve edits.
Omit both executable flags to generate just the editable source, card
libraries and manifest. With `--mirch`, the [study](study.py) also saves
full-precision measurements in `report.json`. Add `--ngspice` for the
four-run comparison. Try changing `load.c=30fF` or asking a new question.

```sh
out/models/mirch run "$deck" --experiment late_B ramp=300ps \
    --ask 'stack_at_launch = at(step.v(dut.stack), 1ns + ramp/2)'
```

## Physical scope and checks

- The [pinned adapter](../../../bench/pdk/sky130.py) verifies the
  [public inputs](../../../bench/pdk/files.sha256) before emitting native
  model cards. The checked declaration explicitly imports the adjacent
  `process.inc`. This example covers the selected HD NAND with nominal
  mismatch, fixed temperature and ideal wires. It makes no extracted
  layout, Liberty timing or silicon accuracy claim.
- Both MOS lengths are 150 nm. Widths of 650 nm NMOS and 1 µm PMOS sit
  on bin boundaries. Each library contains only the selected BSIM4 4.5
  bins, NMOS `.98` and high-threshold PMOS `.89`. The checker verifies
  the bounds and rejects `dut.upper.w=650.5nm` with `E_BIN`. Preserve the
  cell's drain and source orientation, bulk connections, single finger
  and zero wrapper areas, perimeters, squares and layout distances.
- A separate [flat generator](../../../bench/pdk/cases.py) reads the
  actual cell netlist. Its three output crossings and two signed charges
  must match the checked circuit exactly at the same default settings.
  Mirch then refines from 5 ps maximum step and 10⁻⁵ relative tolerance
  to 1 ps and 10⁻⁶.
- The [ngspice checker](../../../bench/pdk/check.py) uses the original
  cell and device wrappers, verifies the selected bins and recounts
  crossings in the saved waveform. Its maximum step and relative
  tolerance change from 5 ps and 10⁻⁵ to 2 ps and 10⁻⁶. The largest
  observed midpoint delay difference between refined runs was 5.1 fs.
  The study requires the decision margin to exceed ten times its observed
  spread, checks signed load charge against −18 fC within 0.01 fC, and
  checks fall time within 0.2 ps and supply energy within 10 aJ of refined
  Mirch.
