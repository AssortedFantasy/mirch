# DC operating points

Run `python3 tests/dc/check.py out/mirch` after building. The tests cover both
input rails on a 1,024-stage level-1 chain, a conflicting drive, a floating
drain, stiff resistors, and prescribed capacitor and inductor states.

[Starting a carry chain](channel-seed.md) explains the compact-model
Newton guess and compares all 256 starts of a 4×4 multiplier.

## Which equilibrium?

```sh
out/mirch run tests/dc/latch.cir
out/mirch run tests/dc/latch.cir lo=1.8 step=-.01
out/mirch run tests/dc/latch.cir lo=.9
python3 tests/dc/sweep.py out/mirch
```

The [latch](latch.cir) has two matched inverters and a 1 kΩ input drive.
At 0.9 V symmetry gives one solution with both nodes at 0.9 V. Another
has `qb = 1.8 V` and `q < 0.45 V`. Its only channel current obeys
`(0.9 − q) / 1000 = 0.001 q (1.35 − q/2) (1 + 0.04 q)` in amperes.
Reflect about half supply to get the third equilibrium. With 10 mV steps
the ascending path ends at 0.4165196372 V, the descending path at
1.3834803628 V and a single cold point at 0.9 V. The test checks both KCL rows
against the transistor equations across 181 points in each direction.

## Two-source characteristic curves

Run `out/mirch run tests/dc/family.cir` and `python3 tests/dc/sweep.py out/mirch`.
Reverse each source independently and compare the branches. See the
[grid and continuation rules](../../docs/native.md#dc-source-sweeps).

### A floating stack can still have a determined output

A NAND with both inputs low has a high output. Its internal series nMOS
node has no unique DC voltage in the ideal level-1 model. Any value
keeping both devices strictly off gives the same zero terminal currents.
To identify these free nodes, try the highest known potential for such an nMOS
stack, or the lowest for a pMOS stack. Each free node must touch at least
two channels of one polarity, drive no gate and have no other DC load.
Check strict cutoff on every incident channel, structural grounding
through the potential channel paths, and **zero** imbalance on every
original equation. The conducting paths still give a nonsingular reduced
Jacobian on all remaining nodes. This proves a local family of equilibria.
It cannot establish global uniqueness or choose an initial charge.

Method `op-cutoff` lists these nodes in `stats.dc_floating`. Probes that
depend on a free voltage have status `undetermined_dc` without a value.
The witness is private to the proof. It cannot seed a transient, small
signal analysis, sensitivity or device bias readout. Supply a physical
leakage path or initial charge where that freedom matters.

## Earlier experiments

[Case histories, failure analyses and replay commands](../../docs/history/dc.md)
