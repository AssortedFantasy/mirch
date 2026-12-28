# Per-instance signed MOS threshold shifts

Start with the [sign convention and edit syntax](../../docs/models.md#shift-one-transistors-threshold).
The original revision `e989348` accepted an explicit BSIM4 `delvto` on
a native M line. A host edit on an omitted field failed. Level 1,
BSIM-CMG, PSP and checked `MOS` also lacked the instance field.

## Offline

```sh
python3 tools/test.py cli/threshold_shift
out/mirch run tests/threshold_shift/pair.mi
out/mirch run tests/threshold_shift/ramp.mi left.delvto=8mV
```

Both transistors in [pair.mi](pair.mi) have 1 V of drive and
200 µA/V² of gain factor. With an 8 mV signed shift, saturation
overdrive is 592 mV for the NMOS and 608 mV for the PMOS. The
two voltage sources should report −35.0464 µA and +36.9664 µA.
The [ramp](ramp.mi) crosses 400 mV plus the instance shift at
400 ps by default and 408 ps with the edit.

## Check compact devices with ngspice 47

Use a combined model build. Only pass trusted modules. Omit a module
option to skip that model. BSIM4 runs in all cases.

```sh
python3 tests/threshold_shift/compact.py out/mirch out/references/bin/ngspice-47 \
    --cmg111 out/models/bsimcmg.osdi --cmg107 out/process/bsimcmg_107.osdi \
    --psp out/process/psp/process.osdi --report
```

The [comparison](compact.py) drives two transistors at identical
bias and geometry on one card. It gives one a +8 mV shift and the
other −12 mV. The positive shift should reduce NMOS current magnitude
and increase PMOS current magnitude. The PSP wrapper starts with its
own 1 mV offset. Four consecutive stream requests check a nominal
binding, an edit on one device, equality after editing the other
device and restoration after both edits disappear.

Ngspice gets the native instance fields directly. Compare each
device's DC current and both quadratures of each drain and the
common gate at 1 GHz with unit gate drive. The tolerance is 10⁻⁸
relative or 1 fA absolute. On the combined build with all three
modules the largest absolute discrepancy over 112 values was
5.13 × 10⁻¹⁷ A or less. This includes both polarities for BSIM4
4.5.0, 4.6.5, 4.7.0 and 4.8.3, CMG 107 and 111 and PSP103VA.
The hosts use the same compact equations. This comparison checks
parameter translation, setup reuse and circuit response. It cannot
establish a process distribution or the accuracy of the equations.
