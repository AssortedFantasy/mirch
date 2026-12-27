# A SKY130 inverter with traceable inputs

Can we explain an apparent timing disagreement before attributing it to the solver?
Start with one high-density inverter at the typical process corner, 25 °C and
1.8 V. Keep the topology fixed until both input polarities work.

## Pin the circuit and its process

Check out [SkyWater's PDK at 7198cf6](https://github.com/google/skywater-pdk/tree/7198cf647113f56041e02abf3eb623692820c5e1).
The parent pins these commits even though the directories say `latest`.
Initialize the two submodules from the root of the pinned checkout.

```sh
git submodule update --init -- libraries/sky130_fd_pr/latest libraries/sky130_fd_sc_hd/latest
```

| Path below `libraries/` | Revision | Entry point |
|---|---|---|
| `sky130_fd_pr/latest` | `f62031a1be9aefe902d6d54cddd6f59b57627436` | [models/sky130.lib.spice](https://raw.githubusercontent.com/google/skywater-pdk-libs-sky130_fd_pr/f62031a1be9aefe902d6d54cddd6f59b57627436/models/sky130.lib.spice), section `tt` |
| `sky130_fd_sc_hd/latest` | `ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1` | [cells/inv/sky130_fd_sc_hd__inv_1.spice](https://raw.githubusercontent.com/google/skywater-pdk-libs-sky130_fd_sc_hd/ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1/cells/inv/sky130_fd_sc_hd__inv_1.spice) |

Hash all resolved includes and record translations, model defaults and tool versions.
Share the acquisition recipe. Check notices before shipping third-party files.

1. Preserve terminal order `A VGND VNB VPB VPWR Y`. Tie VGND and VNB to
   ground, VPB and VPWR to supply. Trace the bodies to the transistor terminals.
   The [reported bias-pin discrepancy](https://github.com/google/skywater-pdk/issues/288)
   makes automatic wiring from Liberty risky.
2. Verify the [geometry scale](https://raw.githubusercontent.com/google/skywater-pdk-libs-sky130_fd_pr/f62031a1be9aefe902d6d54cddd6f59b57627436/models/all.spice) once. The drawn gate lengths
   should both be 0.15 µm. Expect widths of 0.65 µm for the
   [NMOS](https://raw.githubusercontent.com/google/skywater-pdk-libs-sky130_fd_pr/f62031a1be9aefe902d6d54cddd6f59b57627436/cells/nfet_01v8/sky130_fd_pr__nfet_01v8.pm3.spice)
   and 1 µm for the [high-threshold PMOS](https://raw.githubusercontent.com/google/skywater-pdk-libs-sky130_fd_pr/f62031a1be9aefe902d6d54cddd6f59b57627436/cells/pfet_01v8_hvt/sky130_fd_pr__pfet_01v8_hvt.pm3.spice).
   Inspect the selected bins. These model files declare level 54 and version 4.5.
   Record which equations each engine actually uses. Keep comparisons to
   [newer BSIM revisions](../models.md) separate.

## Check an exact table point

The [library conventions](https://raw.githubusercontent.com/google/skywater-pdk-libs-sky130_fd_sc_hd/ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1/timing/sky130_fd_sc_hd__common.lib.json)
use ns, pF, midpoint delays and 20–80% slew. Load Y with 9.52062 fF.
Start from DC equilibrium. At 1 ns drive A linearly between rails over
88.55483 ps, giving 53.1329 ps of input slew. Run each direction separately
to 10 ns. The [TT timing table](https://raw.githubusercontent.com/google/skywater-pdk-libs-sky130_fd_sc_hd/ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1/cells/inv/sky130_fd_sc_hd__inv_1__tt_025C_1v80.lib.json)
gives 61.5784 ps for falling Y and 90.3158 ps for rising Y at row three,
column four. Check arc polarity and units before interpolating other points.

These are characterization values. Parasitics and the characterization deck can
shift them. Compare refined ngspice and Xyce runs only after matching the models.
Shared device code can reproduce a shared defect. Independently check that
integrated load current equals the capacitor's charge change. Reject an absent
edge or wrong rail. Use the [sweep budgets](sweeps.md) against refined traces.

If one engine rejects the library, keep the failure and isolate the first
unsupported construct. Exercise a separate simple MOS inverter while resolving
compatibility. Count it only toward basic device coverage. Once matched,
run the [six-stage chain](activity.md) with a 100 ps full ramp and
10 → 40 → 10 fF load. Treat resized variants as new circuits.
