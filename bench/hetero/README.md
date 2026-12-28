# How much charge reaches a receiver on a low supply?

A 0.8 V [FinFET inverter](../../models/osdi/inverter.cir) drives a
1 fF load and the [input clamp](clamp.va) of another power domain.
The [circuit](receiver.cir) holds the receiving supply at 150 mV.
Count positive current into Vrail over 750 ps. Would the regulator
have to absorb more than 10 fC net? This is an example design limit.

| Clamp area | Rail connection | Net into Vrail | Receiver rail range | Output falls through 0.4 V |
|---|---|---:|---:|---:|
| 1.5 | Ideal | 9.3364 fC | 150 mV | 116.594 ps |
| 3 | Ideal | 13.9247 fC | 150 mV | 118.953 ps |
| 0.5 + 1 | Ideal | 9.3364 fC | 150 mV | 116.594 ps |
| 3 | 1 kΩ feed, 20 fF local | 9.3446 fC | 132.447–182.693 mV | 118.889 ps |

Doubling the clamp area crosses the charge limit. Adding source
impedance changes that decision again. The rail then moves by tens of
millivolts and the regulator current reverses during the falling edge.
The output still reaches at least 772 mV at 90 ps in all four cases.
A specification on the receiver voltage needs its own check.

## Replay

Use an [OSDI build with CMG 111](../../docs/models.md#build-the-example-once)
and the pinned OpenVAF Reloaded v24.0.3mob executable or archive.
The [check](check.py) looks in the model source cache, the ASAP7 module
source cache and the sibling reference tree. Pass `--openvaf PATH` or
`--cmg PATH` to select other copies. It checks the compiler and CMG hashes
and builds the local clamp in a temporary directory. No downloads.

```sh
python3 bench/hetero/check.py --mirch out/mirch --json
python3 bench/hetero/check.py --mirch out/mirch --xyce "$XYCE" --json
```

The second command also regenerates both time resolutions with Xyce
7.10.0. For a single solve with a trusted compiler executable, run

```sh
"$OPENVAF" --target_cpu generic bench/hetero/clamp.va -o out/clamp.osdi
out/mirch --osdi out/models/ng/bsimcmg.osdi --osdi out/clamp.osdi \
  bench/hetero/receiver.cir Npad.area=3
```

OSDI libraries execute native code. Only load libraries you trust.
The card selects a descriptor by name. The host supplies both files.

## Checks and limits

* At a 300 mV gate bias, let `v = V(out) - V(rail)`. The clamp conducts
  `I = A × 70 fA × (exp(v / 33 mV) − 1)` with area multiplier A.
  Charge is `Q = A × 0.4 fF × v + 3 ps × I`. Check KCL at the cathode
  in DC and at 10 GHz using `Y = dI/dv + jω dQ/dv`, including the local
  capacitor when present. Allow 10 pA residual in each analysis.
* The time-domain targets come from Xyce's ADMS implementation of
  BSIM-CMG 111.2.1 and its native diode with grading coefficient zero,
  3 ps transit time and emission coefficient chosen for 33 mV at 27 °C.
  Xyce includes a small shunt and uses a different reverse-bias tail.
  Its transient step caps are 0.2 and 0.1 ps. Compare crossings within
  0.1 ps, signed integrated currents within 0.005 fC and voltages within
  0.5 mV. Each simulator must refine within one fifth of those budgets.
  Mirch halves its 1 ps cap and tightens both tolerances fivefold.
* The split case puts two different instances on one card and reverses
  the library order. Their parallel currents and charges must add to
  the original device. A missing clamp library and a misspelled area
  must both fail with a diagnostic naming the missing input.

At baseline `47fcc29`, the second `--osdi` was rejected. With descriptor
binding all 16 solves passed. The largest observed discrepancies against
the saved transient targets were 0.207 fs, 0.000107 fC and 0.208 µV
rounded up. A sample run on shared Linux x86-64 took 2.45 s including
model compilation and checks. The 16 fresh Mirch processes took 1.79 s
including deck writes and result parsing. Peak child RSS was 128,376 KiB
including the compiler. Timing varies with contention.

These synthetic cards exercise model integration. The clamp omits
breakdown, thermal effects and series resistance. The receiving supply
can sink arbitrary current. Assessing input protection or back-powering
in silicon requires a process model and a credible off-state supply.

## Would resizing the clamp help?

```sh
python3 bench/hetero/check.py --mirch out/mirch --sensitivity --json
```

This checks `sensitivity --wrt Npad.area` and brings the run to 34 solves.
For a DC prediction, freeze the terminal voltages. An extra unit of
area draws the original clamp current divided by total area, even
for the split pair. Apply that current from output to rail in the
linearized circuit. The test measures the response in the opposite
direction with a 1 A AC source at 1 Hz and scales its real part by
`−I(Vrail) / total_area`. One hertz approximates DC for these picosecond
time constants. This checks the adjoint using the same circuit Jacobian
without perturbing a model parameter.

At 300 mV input the weak supply gives −7.211 mV of output change per
area unit. For this topology also compare against centered area edits
of ±0.01 and ±0.005. Require relative agreement within 0.002% for
the real gain and imaginary regulator current at 10 GHz and 0.1% for
the two crossings and two signed charges. The backfeed derivative
was +1.31494 fC per area unit.

The transient derivative check targets those four measurements only.
In a separate trial on the ideal rail with the two rail extrema
omitted, the derivative of the roughly 10 nV low output sampled at
400 ps failed the projected derivative consistency check. Its primal
voltage passed. No derivative accuracy claim is made for that plateau.
