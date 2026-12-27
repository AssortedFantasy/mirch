# How wide should a routing switch be?

For one loaded FPGA switch, **135 nm** used the least switch-rail energy
among four pass-transistor widths that we tested against a 160 ps target.
**180 nm** was fastest. Widening to 270 nm slowed the path. Reusing the
previous width's interconnect would reverse that last conclusion.

[COFFE 2](https://doi.org/10.1145/3301298) generates a two-level 4 × 3
mux, a preceding mux to shape its input and two four-tile routing loads.
The loads include active, partially selected and off branches and
connection-block taps. The two example architectures request 10 inputs
and implement 12. The generated circuits contain 143 resistors and 286
capacitors each, with 148 MOS devices for NMOS pass switches plus level
restorers or 266 for CMOS transmission gates.

## Run the experiment

Use Python 3.10+, PyYAML, [Mirch with BSIM4](../../docs/models.md#build-the-example-once)
and optionally ngspice 47 with KLU. This script imports Python code from
the [pinned COFFE checkout](https://github.com/vaughnbetz/COFFE/tree/098710234df938655ff3e9261434c46d4f5b3990).
Use a trusted, unmodified checkout. It stays separate from Mirch.

For the external comparisons, follow the [reference setup](../../docs/references.md).

```sh
coffe=out/COFFE
git clone https://github.com/vaughnbetz/COFFE.git "$coffe"
git -C "$coffe" checkout --detach 098710234df938655ff3e9261434c46d4f5b3990
ng=out/references/bin/ngspice-47
for kind in ptran tgate
do
    python3 examples/coffe/switch.py "$coffe" "out/coffe/$kind" \
        --retarget-ptm-4.8.3 --switch "$kind" --ngspice "$ng"
done
```

Use a **new output directory** each time. Omit `--ngspice "$ng"` for Mirch
alone. Set `--mirch PATH` to change the default `out/models/mirch`. Add
`--refine` to tighten both solves. The output includes COFFE's generated
sources, the actual parameters, runnable decks, logs and full precision
`results.json`. For instance, run `out/models/mirch out/coffe/ptran/x3/mirch.cir`
to inspect the 135 nm case. Keep generated materials local and review
upstream terms before redistributing any code, decks or models.

[The script](switch.py) calls COFFE's architecture reader, FPGA generator
and `tran_sizing.run_combo`. COFFE updates area and wire RC and gets back
both delays from Mirch. The host ranks a bounded grid instead of invoking
the full optimizer. Each increment is 45 nm. The first-stage change
affects **every** switch-block mux including the wave shaper and load,
and both devices of each transmission gate. The second stage remains
180 nm. The topology edit also changes the connection blocks and the
floorplan estimate. This comparison describes the complete generated paths.

## Measurements

The active switch input and the next switch input define each delay
at 0.4 V. Both directions must meet the deadline. We check that the
receiver is above 0.72 V at 1 ns and below 0.08 V at 7 ns. Energy is
−0.8 V times integrated current through the dedicated `V_SB_MUX` supply
over 0–4 ns, including leakage. Wave shaping, SRAM supply and the rest
of the tile draw from separate rails. Area is COFFE's mux estimate
including configuration SRAM.

| Switch | Width (nm) | Area (µm²) | Rise (ps) | Fall (ps) | Energy (fJ) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pass | 90 | 1.7888 | 105.544 | 165.992 | 53.777 |
| Pass | 135 | 1.8761 | 102.054 | 156.996 | 54.139 |
| Pass | 180 | 1.9567 | 101.980 | 155.301 | 55.219 |
| Pass | 270 | 2.1062 | 103.895 | 156.546 | 57.348 |
| Transmission gate | 90 | 2.4548 | 145.030 | 183.397 | 69.545 |
| Transmission gate | 135 | 2.6370 | 140.570 | 179.814 | 70.516 |
| Transmission gate | 180 | 2.8043 | 141.867 | 182.529 | 72.652 |
| Transmission gate | 270 | 3.1134 | 147.349 | 190.563 | 76.774 |

## A false pass with stale interconnect

Try a 154 ps target. Both widths miss. Then deliberately keep all wire
resistances and capacitances from the first width while changing transistor
geometry. Both solvers now predict that 270 nm passes at about 151.69 ps.
The actual recalculated case misses at 156.55 ps. For example, first-stage
mux wire resistance grows from 121.76 to 146.27 Ω and general routing
resistance from 950.32 to 975.57 Ω. A simulator can reuse the topology
here only if it also applies the dependent RC edits.

```sh
python3 examples/coffe/switch.py "$coffe" out/coffe/live --switch ptran \
    --retarget-ptm-4.8.3 --sizes 4 6 --deadline-ps 154 --ngspice "$ng"
python3 examples/coffe/switch.py "$coffe" out/coffe/held --switch ptran \
    --retarget-ptm-4.8.3 --sizes 4 6 --deadline-ps 154 --ngspice "$ng" \
    --freeze-first-wires
```

## Scope and checks

- The [adapter](deck.py) checks the generated library and test bench
  digests. It accepts only these two switch cases. It maps ground to
  node zero, resolves the formal probe ports, evaluates MOS junction
  dimensions and wire fractions for Mirch, and emits a deck per point.
  ngspice evaluates the original geometry and wire expressions itself.
  No HSPICE execution or general HSPICE compatibility is claimed.
- **Model change.** The [PTM 22 nm bulk HP cards supplied with COFFE](https://github.com/vaughnbetz/COFFE/blob/098710234df938655ff3e9261434c46d4f5b3990/spice_models/ptm_22nm_bulk_hp.l)
  specify unsupported BSIM4 4.0. The required flag selects 4.8.3 for both
  solvers and preserves the other parameters. ngspice warns that the
  resulting NGATE is 10¹⁷ cm⁻³. We preserve that warning in the logs.
  This is an exploratory model change without process calibration.
  Both runs use 27 °C, VDD 0.8 V, SRAM 1 V and explicit 1 ps rise and
  fall times in place of zero. We interpret the generated `AT=7nn` as 7 ns.
- The [reference](reference.py) checks the sequence of crossings on
  ngspice's accepted points, interpolates events and integrates signed
  current through 4 ns. Limits are 1 ps per crossing and delay, 1 mV
  per sample and 1% on charge. All deadline classifications and the
  lowest-energy choice must agree. Missing events, failed solves and
  discrepancies stop the run. A successful sweep with no qualifying
  device records a null choice.
- With the Mirch build whose SHA-256 begins `82364aea9556c4f3` and ngspice 47,
  the eight cases differed by at most 0.013 ps in path delay and 0.009%
  in energy. Refining changed each solver's delays by less than 0.012 ps
  and energies by less than 0.008%, preserving the choices. The solvers
  share BSIM4 device equations. Agreement tests circuit assembly, numerical
  integration and measurements. It cannot establish process accuracy.
