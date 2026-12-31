# ASAP7 predictive FinFETs

Use [ASU's ASAP7](https://asap.asu.edu/) r1p7 for research on a predictive
7 nm process. This is a schematic MOS flow. It does not qualify designs
for fabrication, estimate layout parasitics or validate silicon.

The [process guide](../../docs/pdk.md#use-the-corresponding-compiled-model)
shows the short path to a runnable example. The [standard cell
example](../../examples/asap7/README.md) adds extracted parasitics.
For long idle periods, see [stationary steps](EVAL.md) for a comparison
with full evaluations and the conditions that disable reuse.

The [four-cell SRAM column](SRAM.md) checks whether faster writes cost
the stored bit on read, including per-transistor threshold shifts, DC
branch selection and an independent ngspice replay.
The [16-row SRAM bank](BANK.md) locates a single destructive read at
100,356 unknowns and tests when a shared supply invalidates column reuse.

## Run an inverter and resize it

Follow the [source and compiler setup](../../models/osdi/README.md#build-the-optional-solver-and-model)
for Linux x86-64. Use the same ngspice 47 and Xyce 7.10.0 source trees
and the OpenVAF Reloaded v24.0.3mob archive. Only the header and the
Verilog-A sources are needed to build Mirch. Execute from the project root.

```sh
make -j4 osdi NGSOURCE="$NGSOURCE"
python3 models/osdi/build107.py "$XYCE_SOURCE" out/openvaf.tgz out/bsimcmg_107.osdi
python3 tools/pdk.py init asap7 out/asap7-tt --cache out/asap7 --corner tt --fetch
python3 tools/pdk.py verify out/asap7-tt --cache out/asap7
out/mirch-osdi --osdi out/bsimcmg_107.osdi run out/asap7-tt/inverter.mi
out/mirch-osdi --osdi out/bsimcmg_107.osdi run out/asap7-tt/inverter.mi pull_up.nfin=5
```

The combined solver `out/mirch-models` and the installed launcher
`out/models/mirch` also accept the explicit `--osdi` option. For a
process example installed under `out/process`, use
`out/models/mirch --osdi out/process/bsimcmg_107.osdi run out/process/asap7/inverter.mi`.

With a local [pinned PDK checkout](https://github.com/The-OpenROAD-Project/asap7_pdk_r1p7/tree/58d72c9d291e186a77468586ab0c43d8a21eda6a),
give its root to `--cache` and omit `--fetch`. The [importer](cards.py)
checks the SHA-256 hashes of the three dated HSPICE files and the BSD
3-Clause license. The undated upstream paths are symbolic links. A local
export preserves the license notice. No third-party card data, model
sources or binaries are kept in this repository.

**Only load trusted modules.** An OSDI library executes native code before
descriptor checks. Pass one module per process. CMG 107 and CMG 111
require different modules. The [builder](../../models/osdi/build107.py)
accepts the pinned archive or executable and checks its hash, all eight
used Verilog-A inputs and the generated generic x86-64 module.

On the 0.7 V, 25 °C TT example with 50 ps ramps and a 5 fF load, the
three-fin NMOS and PMOS gave 29.38 ps falling and 33.85 ps rising delay.
Using five PMOS fins gave 29.60 ps and 25.60 ps. Delivered rail energy
in the 5 ns window went from 2.528 fJ to 2.549 fJ. These measurements
exclude input driver energy. Both devices use the 21 nm card length.

For a quicker sizing sweep, see [step limits and source charge](STEPS.md).
The screen and refinement commands keep the supplied inverter file intact.
The replay checks their timing, signed supply charge and output waveform
against ngspice and Xyce.

## Use the cards directly

Choose one of `tt`, `ss` or `ff`. Each library has both polarities of
`lvt`, `rvt`, `slvt` and `sram`. Terminals are drain, gate, source and
substrate. Set the number of fins with `nfin`. The model accepts positive
real values for exploration. Use integer fins for discrete sizing.

```sh
python3 bench/asap7/cards.py emit out/asap7 --corner tt > out/asap7.inc
cat > out/asap7-current.cir <<'CIR'
.include asap7.inc
.temp 25
Vg g 0 0.7
Vd d 0 0.7
M1 d g 0 0 nmos_rvt nfin=3
.op
.measure drain i(Vd)
.end
CIR
out/mirch-osdi --osdi out/bsimcmg_107.osdi run out/asap7-current.cir
out/mirch-osdi --osdi out/bsimcmg_107.osdi --inspect out/asap7-current.cir
```

The supply reports −112.046050991894 µA. A native deck can override
the card length with `M1.l`. A design in the `.mi` language specifies
both length and fin count explicitly. Use `--inspect` to see the bound
geometry, numeric fields, model level, version and four private voltages.

## What changed in the model interface

- The ASAP7 files request HSPICE level 72 version 107. The adapter checks
  both and selects level 107, using the University of California, Berkeley
  BSIM Research Group's [BSIM-CMG 107.0.0](https://github.com/Xyce/Xyce/tree/a592a42ae7472151d1c8e3bca0ca62d27476f2f3/utils/ADMS/examples/bsimcmg_107.0.0/code)
  from Xyce. The source headers give the University of California license
  and attribution terms. The builder translates ADMS annotations and
  names the module `bsimcmg_107`. Polarity sets DEVTYPE to 1 for NMOS
  and 0 for PMOS. The isothermal, quasi-static source has no gate
  resistance model. Nonzero SHMOD, NQSMOD and RGATEMOD fail.
- All numeric fields remain in order with the original literals, including
  the extra QMTCENCV on the fast PMOS LVT card. The compiler computes
  `0.1n` as `0.1 * 1e-9`, one ULP above `1e-10`. The builder spells
  the same inclusive EOTACC bound as `1e-10`. A value below the bound
  still fails. Xyce emits this one range warning on the NMOS cards. The
  checker matches that exact diagnostic and rejects other warnings.
  All cards specify CAPMOD=0, so this accumulation path is inactive.
- The model retains intrinsic nodes `di` and `si` and clamps both
  contact resistances to at least 1 mΩ. At 0.7 V one binary64 spacing
  divided by 1 mΩ is about 111 fA. Direct subtraction failed DC with a
  46.9 fA residual. Two private voltages `ddrop` and `sdrop` enforce
  each contact drop separately. For the drain, enforce
  `V(ddrop) + V(di,d) = 0` with a 1 S row and use `V(ddrop) / Rdrain`
  for current. This preserves the original resistance and charge equations.
- Source interpolation counts the intrinsic charge behind each contact.
  Adding the two node balances cancels contact current. Newton still
  solves both balances. Near cancellation, the stage residual test for
  these two intrinsic nodes estimates charge roundoff from individual
  terminal charges and the local charge Jacobian times absolute voltages.
  It does this only after a small Newton update. The separate endpoint
  KCL and voltage checks remain in force. Without these terms some
  10 ps ramps exhausted the representable timesteps at a pulse corner.

### Contact interpolation in a two-clock pump

At `f2f8c27`, 100,000 SDIRK2 steps of the [FF pump](../../tests/bdf/edges/pump.cir)
reached only 1.28 attoseconds beyond the first 25 ps clock corner.
M2's source and gate were at 1.378 V and its drain at −0.356 V.
The auxiliary voltage representing its source contact changed by about
150 nV. Testing that difference against its own near-zero scale forced
the solver to resolve a very fast internal mode.

Check the model separately by driving the three terminals of M2 with
independent sources at the measured voltages. Perturbing the source
by ±1 µV gives ΔQs/ΔVs = −58.1374 aF. At the corner the intrinsic
charge Jacobian in drain, source order was approximately
`[[314.19, 23.67], [478.13, −58.14]]` aF. Its negative determinant
implies one negative eigenvalue. With 1 mΩ contacts and fixed pins,
the corresponding time constant is about −86 zeptoseconds. The full
linearization also has a growing mode near 1.16 × 10¹⁹ s⁻¹.
This is a property of the model at this bias. It gives no evidence
that a physical transistor operates on this time scale.

SDIRK2, BDF and trap now scale the auxiliary difference's interpolation
test by the largest of its own magnitude and its two operand voltages.
Both voltages retain their individual tests. The resistance, storage,
Newton and endpoint balance checks are unchanged. Reproduce the
[charge and reversal checks](../../tests/bdf/pump.py) with the
all-corners kit and a model-enabled binary.

```sh
python3 tests/bdf/pump.py out/mirch-models
```

At 580 ps the three methods gave 0.55752778 to 0.55752892 V.
Reversing M2 and comparing to refined BDF agreed within 1 µV
with both 5 and 6 ps ramps. Since Cfly1 is the only load on clock 1,
the integral of its source current must equal 100 fF × ΔV(n1,c1).
The discrepancy was under 1 aC. With SDIRK2 the integrated drain
current of M3, resistor current and output capacitor charge change
summed to within 0.001 aC, including a run with a 100 µΩ supply shunt.

These results check the output on the clock time scale. They do not
resolve the growing contact mode. At `rtol=1e-7 atol=1e-10` with a 1 ps
step cap all three methods still stalled. With the added supply shunt
or an M3 drain integral, explicit BDF and trap could also stall
at default tolerances. Those current tests remain active.

## Reference experiments

Set `NGSPICE` to ngspice 47 with OSDI and `XYCE` to Xyce 7.10.0 with
ADMS level 107. Run the [comparison](check.py) with the verified cache.

```sh
python3 bench/asap7/check.py out/asap7 out/mirch-osdi out/bsimcmg_107.osdi \
  "$NGSPICE" "$XYCE" --stress --report > out/asap7-results.jsonl
```

Omit `--report` for quiet checks. The smaller default run includes the
two 10 ps regressions. Xyce reads the upstream model text with only the
two selector changes and uses its own ADMS implementation. ngspice
shares the OSDI module with Mirch and exercises a separate host and solver.

The same check compares inverter noise with ngspice for all 24 cards.
With three fins per device, 2 fF load and 25 °C, the TT RVT
pair biased at 0.35 V gave 3.98303 × 10⁻¹¹ V²/Hz output power density
at 100 Hz. The check repeats at 0.30, 0.35 and 0.40 V for all four
threshold pairs and all three corners. Across 360 frequency points
from 100 Hz to 100 GHz, the largest relative discrepancy in input or
output power density was 8.24 × 10⁻¹⁰, rounded up. Both programs use
the same compact equations. The high end exercises their phase response
without establishing model accuracy at those frequencies.

At revision `eae61f0` the full run compared 216 signed DC drain currents.
The 24 cards each saw gate voltages of 0, 0.35 and 0.7 V at three
temperature and fin-count pairs (−40 °C and 1, 25 °C and 3, 125 °C and 5).
The largest discrepancy was 4.42 × 10⁻¹⁸ A, rounded up. The comparison allows
1 fA plus 10⁻⁹ of the Xyce current magnitude.

The 26 inverter cases at 25 °C cover every corner and threshold choice
with 50 ps ramps into 2 fF and 10 ps ramps into 1 fF. The TT RVT 2 fF
case also checks two and five PMOS fins. Supply is 0.7 V, crossings
are at 0.35 V and charge is the integral of signed supply current.
The reference reader requires two crossings and complete time coverage.

| Quantity | Largest baseline Mirch difference from either refined reference | Limit |
|---|---:|---:|
| Falling or rising crossing | 0.134 fs | 100 fs |
| Output maximum or minimum | 1.66 µV | 500 µV |
| Signed supply charge | 5.04 × 10⁻²⁰ C | 5 × 10⁻¹⁸ C |

Each engine must refine within one fifth of the limit. Mirch halves
the step cap (1 ps or 0.2 ps) and tightens relative and absolute tolerances
from 10⁻⁵ and 10⁻⁸ to 2 × 10⁻⁶ and 2 × 10⁻⁹. The reference caps halve
from 0.2 ps or 0.05 ps with Gear integration. ngspice 47 stalled on TT
SRAM at 0.1 pA current tolerance and on the 10 ps FF SRAM case at 1 pA.
Both resolutions use 1 pA except that FF SRAM stress case, which uses
2 pA at both resolutions. The same accuracy limits apply throughout.
The results are comparisons on these decks, without a certified bound
or a speed claim.

### Contact charge at tight tolerances

Use the unedited 5 fF TT starter from the setup above.

```sh
python3 bench/asap7/tight.py out/mirch-osdi out/bsimcmg_107.osdi out/asap7-tt/inverter.mi
```

At revision `39c9f6d`, the first 50 ps ramp at 500 ps requested
sub-attosecond steps to resolve the contact voltages. With
`step.maxstep=100ps step.rtol=1e-7 step.atol=0.1nV`, subtracting rounded
terminal charges stalled Newton even after shrinking to one representable
time increment. Omitting branch updates in an earlier diagnostic still
failed the separate source-node KCL check at 204 fA against a 127 fA
limit. Both checks remain enabled.

The [differential charge check](../../docs/history/transient.md#displacement-current-near-a-breakpoint)
now applies to static charge models beyond CMG 107. It tests a short
step when `h ≤ √ε t` or when rounding a node charge could compete with
the absolute current allowance. It keeps the same choice of charge
integration across all terminals in each connected charge network,
including the internal contacts. Stationary stage reuse separately
requires that any time-dependent drives be piecewise affine voltage
sources.

At `37360fd` this run took 53,137 accepted and 64 rejected steps. Falling
and rising delays were 29.37637 ps and 33.85403 ps, with signed rail charge
−3.610687 fC. Reducing the cap to 20 ps changed the delays by at most
2.4 × 10⁻²⁰ s and charge by 1.4 × 10⁻²⁵ C. These are same-solver
refinements of the starter.

For an external check on the same load and both step caps, repeat
the [step comparison](STEPS.md) with `--case starter --tight`. At
`2a09520`, the ordinary and stage-charge runs agreed with the finer
Gear traces from Xyce and ngspice to within 0.041 fs at crossings,
0.010 aC in signed supply charge and 3.54 µV at 202 sampled times.
These observed differences include reference discretization error.
Neither a local voltage tolerance nor a finite set of samples supplies
a global waveform bound.
