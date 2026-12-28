# A hot resistor has two temperature laws in the same package

A GF180MCU `ppolyf_u_1k` strip has a poly body and two contacts. For a
20 µm × 1 µm strip at the typical corner, going from 25 °C to 125 °C
multiplies the body by 0.9312 and each contact by 0.633. At 1 µA the
expected drops are 19.19201185 mV across the body and 55.73974650 µV
across each contact. Applying the body's law to the total resistance
would miss about 52.5 µV. Measuring all three drops catches the error.

From base `47fcc29`, run the ordinary checks and optionally the
[GF180 checks](../../bench/gf180/README.md) with a local cache.

```sh
python3 tools/test.py cli/tempco
python3 tests/tempco/gf180.py out/mirch out/process/cache/gf180
```

The second command reads the manufacturer subcircuits through the
existing [Python adapter](../../bench/gf180/passives.py). The adapter
predicts component values independently of the native parser. The
generated input retains the local contact and substrate cards and
their actual geometry expressions. It disables statistical terms,
verifies both body voltage coefficients are zero, then rewrites
the linear body's explicit temperature factor into TC1 and TC2.
The native solver matched all three drops and both substrate
capacitances across 18 cases, covering the 1k and 2k families,
three corners and −40, 25 and 125 °C. This exercises a deterministic
subset. It does not establish arbitrary raw wrapper compatibility,
noise model accuracy on silicon or self-heating.

An independent series check uses this input with ngspice 47.

```text
Temperature test
Vdrive top 0 1
R1 top a 1k tc1=-0.000939 tc2=2.51e-6
R2 a b 1k tce=0.5
Rt b 0 contact l=1u w=970.4n
.model contact r (rsh=85.45 tnom=25 tc1=-.00792 tc2=4.25e-5)
.temp 125
.op
.end
```

Save as `out/series.cir` and run `ngspice -b -r out/series.raw out/series.cir`.
For Mirch omit the title and append `.measure a v(a)`, `.measure b v(b)`
and `.measure source i(Vdrive)` before `.end`. Summing resistances
with 98 K across the nominal reference for R1 and R2 and 100 K
for Rt gives 382.23784684 µA. Both simulators gave 0.64372220348 V
at a, 0.02130584068 V at b and −382.23784684 µA into Vdrive.
