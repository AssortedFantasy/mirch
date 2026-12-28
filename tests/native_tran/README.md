# Does the hold capacitor start at 0.9 V or 1.9 V?

The [input](hold.cir) specifies one plate of a capacitor between a
1 V rail and an output with a 1 kΩ leak to ground. The choice of startup
changes the measurement by 368 mV after 1 µs.

```sh
make out/mirch
out/mirch tests/native_tran/hold.cir
sed 's/^\.tran.*/& UIC/' tests/native_tran/hold.cir | out/mirch -
python3 tools/test.py cli/native_tran
```

The starting revision was `47fcc29`. A constrained operating point
stores 1 V − 0.9 V = 0.1 V across the capacitor. UIC skips that solve.
The unspecified rail starts at zero for the charge calculation, giving
−0.9 V. The ideal 1 V source then lifts the output to 1.9 V. In either
case the output decays as `V(0+) exp(-t / 1 µs)` and the initial rail
source current is `-V(0+) / 1 kΩ`.

| Start | Rail current at 0+ | Predicted at 1 µs | Mirch at 1 µs | ngspice 47 at 1 µs |
|---|---:|---:|---:|---:|
| Clamped DC | −0.9 mA | 0.331091497 V | 0.331093177 V | 0.331092 V |
| UIC | −1.9 mA | 0.698970938 V | 0.698970938 V | 0.698967 V |

The measurement used the default dispatch on the stated base with this
change. The clamped circuit used SDIRK2, the UIC circuit used an analytic
RC solution. To repeat the reference measurement with ngspice 47 on PATH,
use the same circuit and replace the measurement cards.

```sh
for mode in '' UIC
do
  sed -e "/^\\.tran/s/$/ $mode/" -e '/^\.measure/d' \
      -e '/^\.end/i .measure tran sample FIND v(out) AT=1u' \
      tests/native_tran/hold.cir | ngspice -b
done
```

[The checks](check.py) also change the storage element to an inductor.
Clamping one end at 1 V leaves 100 mA through it, so the released node
must jump to −1 V. Merely copying the clamped operating point gives the
wrong sign. An off-state MOS stack checks that overlap charge survives
release. A delayed saved window must exclude an earlier crossing while
preserving its charging history.

The [NAND charge-sharing fixture](../charge/nand.cir) also checks
the same decision with device `ic=` fields, a clamped DC start and
nodal UIC. Starting the hidden 50 fF node at zero gives a minimum output
of 0.188914 V with clamped DC and 0.188914 V with nodal UIC, rounded to
six decimals. Starting it at 0.8 V leaves the output at 1 V in both
runs. The internal charge determines whether the output dips below
half the supply.

These are ideal circuit predictions. A real clamp has a release time,
switch charge injection and leakage. Models with hidden charge can
require a [finite current release](../prebias/README.md).
