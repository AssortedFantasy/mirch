# Eleven transient replays

These are Neon's eleven reproductions against `f2f8c27`. Only the adder,
ring and quiet stack finished here within 14 seconds at that revision.
The four FinFET decks now select the equivalent FF section from a prepared
[ASAP7 kit](../../../docs/pdk.md). No process cards are copied here.

```sh
python3 tests/bdf/edges.py out/mirch core --show
# With BSIM4
python3 tests/bdf/edges.py out/mirch bulk stack long --show
# With BSIM4, OSDI and out/process/asap7-corners
python3 tests/bdf/edges.py out/mirch all --show
```

The [driver](../edges.py) checks measurements, additional samples and an
accepted-step ceiling. The timeout catches hangs. It is not a speed target.
The two **unresolved** cases must either return the specific diagnostic
with no results or pass the original voltage checks. A green test run
therefore does not imply all eleven circuits solved.

| Original | Deck | What to check |
|---|---|---|
| 01–02 | [hold](hold.cir), [hold-rds](hold-rds.cir) | A smooth sine can trigger a false storage jump. Check both acquisitions and integrate the 50 fF hold current across the trap restart. |
| 03 | [bridge](bridge.cir) | Transit time stores charge even with zero depletion capacitance. From 2.9 to 3 ms both paths turn off and the output must decay by exp(−0.5). |
| 04 | [pass](pass.cir) | [Keep the gate and contact corrections coupled](../../../docs/history/dc.md#an-off-transmission-gate-driving-an-inverter) when freezing a small update breaks current balance. |
| 05 | [shifter](shifter.cir) | [Recover the operating point](../../../docs/history/dc.md#releasing-a-stalled-bias-at-full-supply) at full supply. Check both branches after switching. |
| 06, 10 | [oai](oai.cir), [nor](nor.cir) | **Unresolved** at 3.3 V. Inspect the PMOS body and repeat with explicit junction geometry. |
| 07 | [pump](pump.cir) | Check the first three cycles. The [pump test](../pump.py) also checks charge balance and source–drain reversal. |
| 08–09 | [carry](carry.cir), [ring](ring.cir) | Check both carry edges and exactly 22 rises and 23 falls through 0.9 V on the ring. These longer runs are opt-in. |
| 11 | [quiet](quiet.cir) | Check the earlier pulse and 12.61 µV final sample. The largest reported backward error can approach the refinement threshold on a successful solve. |

The two 3.3 V stacks run into repeated Newton failures at about 12.09 ns
and 5.300013 ns. The first failure starts **during** the input ramp.
See the [one-device reduction](../../../docs/history/bsim4.md#when-the-body-charge-turns-around)
for a charge minimum and a test independent of the transient integrator.
Both original decks omit source and drain area and perimeter. As a control,
give each junction a rectangular extension of 0.1 µm across the device width
and repeat at tenfold tighter tolerances. Both controls finish. The OAI
voltage at 19 ns is then 1.19324 mV. This is a different circuit. Neither
the geometry nor a stabilizing capacitor is inferred by the solver.

## Reference measurements

For the voltage targets we replayed all eleven decks in ngspice 47 at
27 °C with Gear, order two, `reltol=1e-5 abstol=1e-11 vntol=1e-7
chgtol=1e-17 itl4=200`. Use the original stop, set both output interval
and maximum step to the deck's maxstep divided by 100, then 200.
Use the FF OSDI module with N instances and `bsimcmg_107` cards
(`devtype=1` for NMOS and 0 for PMOS). Interpolate the output at the
requested times. Check that each trajectory actually reaches the stop.
Some BSIM4 cards with no diffusion squares specified report a conductance
reset to 1,000 S.

The target voltages moved by less than 7 µV between reference runs,
except for the ring at 29 ns. Its 1.81 mV difference accompanies a
change in mean period over the last ten cycles from 1.350848 to
1.350722 ns. Both runs counted the same edges. Gear also finished the
two original stacks at these settings. A 1 ps step ceiling can still
miss motion on the few-femtosecond scale.

On the bridge, Mirch reported `worst_backward_error=1` and 497
`underflow_rows`. This is a different effect from the quiet stack's
refinement threshold. The [linear check](../../linear/README.md)
keeps the raw relative discrepancy even in rows where the absolute
residual fits the rounding bound for subnormal values. The bridge
gave 14.242765 V at 2.9 ms against 14.242767 V on the finer Gear run.
