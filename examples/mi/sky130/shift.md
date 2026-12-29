# What did the level shifter remember?

[Prepare the HD library](../../../docs/pdk.md#keep-the-body-terminals-on-sky130-hd)
and run [shift.mi](shift.mi). One PMOS body connects to the low rail.
Suppose a translator follows the convention in an ordinary inverter and
puts every PMOS body on the high rail. Would a timing check catch it?

The table gives both edges at 0.9 V from ngspice 47 with the original
SkyWater wrappers. The changed row moves **only** the body of X5 from
LOWLVPWR to VPB. Each input starts at 0 V, rises after 1 ns with a 100 ps
ramp, holds the low-domain supply voltage for 2 ns and falls in 100 ps.
The high rail is 1.8 V. The output sees a 10 fF load at 25 °C.

| Corner | Low rail | X5 body | Rise | Fall | Output at 6 ns |
|---|---:|---|---:|---:|---:|
| TT | 1.2 V | LOWLVPWR | 1.28315 ns | 3.49073 ns | 0 V |
| TT | 1.0 V | LOWLVPWR | 1.30493 ns | 4.22560 ns | 0 V |
| TT | 1.0 V | VPB | 1.30295 ns | Missing | 1.8 V |
| FF | 1.0 V | LOWLVPWR | 1.23863 ns | 3.59403 ns | 0 V |
| SS | 1.0 V | LOWLVPWR | Missing | Missing | 0 V |

Checking only the first transition within 2 ps accepts the changed cell.
Across the supported HD schematics, 81 of 8,339 transistors connect
their bodies to something other than VNB for NMOS or
VPB for PMOS. The [adapter](../../../bench/pdk/skyhd.py) preserves each
D, G, S and B connection. It applies the global micrometre scale to
wrapper dimensions. For example, `650000u` at this boundary becomes 650 nm.

## Same number of crossings, opposite rails

Try the slow corner at a low-domain supply of 0.8 V. This is a stress
experiment outside any claim about the intended operating range.
Both commands exit 1 because the requested crossings after 950 ps are
missing. Both solves finished.

```sh
m=out/mirch
"$m" run out/shift/shift.mi hd.process.section=ss low=800mV
"$m" run out/shift/shift.mi hd.process.section=ss low=800mV initial_high=0V initial_low=0V
```

With constant supplies and DC initialization, **Mirch starts high and
ngspice starts low**. Neither output crosses the midpoint by 6 ns.
The cross-coupled internal nodes permit different operating points.
The feedback node `dut.a_714_58_hash` gives a way to see which state
the solver found. These values are measured 950 ps into the experiment.

| Setup | Mirch output | ngspice output | Mirch feedback | ngspice feedback |
|---|---:|---:|---:|---:|
| Constant supplies, default DC | 1.8 V | 0 V | 558 mV | 1.8 V |
| Same, with an ngspice DC hint | 1.8 V | 1.8 V | 558 mV | 558 mV |
| Mirch prebias, ngspice default DC | 0 V | 0 V | 1.8 V | 1.8 V |
| Explicit rail ramps in both | 1.799 V | 1.799 V | 815 mV | 815 mV |

The hint seeds ngspice Newton iterations near Mirch's solution. It
helps reproduce that branch and provides no independent evidence that a
physical part starts there. The prebias trial is a different experiment.
It temporarily clamps the feedback node to 1.8 V, then ramps the solved
clamp current to zero over 5 ps. The last row is the second command
above. Both supplies start at zero. The high supply rises in the first
100 ps and the low one from 500 to 600 ps. The trials leave stability,
noise, mismatch and actual board startup open.

## Check against the original schematics

With [ngspice 47](../../../docs/references.md) in `NGSPICE`, run

```sh
cache=${XDG_CACHE_HOME:-$HOME/.cache}/mirch/sky130
python3 tests/pdk/cells.py "$cache" out/mirch --sky130
python3 tests/skyfamily/shift.py "$cache" out/mirch "$NGSPICE" --report
```

The [first check](../../../tests/pdk/cells.py) elaborates 425 cells at
each of five process sections. The [second](../../../tests/skyfamily/shift.py)
runs the nine experiments above on two grids. The default DC disagreement
is printed separately. The eight comparisons include the two targeted
branch probes. For the reference, ngspice reads the original cell and
transistor subcircuits with `.option scale=1u`. Mirch uses the generated
library in SI units. Both engines share BSIM4 equations.

The test also includes all 437 unmodified HD schematics together in the
[native deck](shift.cir) with [global supplies](../../../docs/pdk.md#run-an-unmodified-sky130-hd-schematic).
It compares the four unedited input pulses, ramp and default DC branch
probe against the refined `.mi` results, including missing crossings and
both supply integrals. Across these six native comparisons the largest
edge difference was 0.344 fs and the largest charge difference was
0.070 aC. This checks how the same circuit is connected and scaled.
Both paths use Mirch for the solve.

Across those eight comparisons the first Mirch grid differed from the
refined reference by at most 1.68 fs per crossing, 11 µV per voltage
and 1.59 aC per supply integral. The limits are 1 ps, 1 mV and 100 aC,
with one fifth allowed between grids within an engine. The integral
covers the whole 6 ns, including the rails' startup when they ramp.
Mirch uses 10 and 5 ps caps and relative tolerances 10⁻⁴ and 5 × 10⁻⁵.
The reference uses Gear with 0.5 and 0.25 ps caps.

An earlier refinement attempt at 2 × 10⁻⁵ failed the current residual
check at X5's internal body contact just after 3.1 ns in the 1.2 V TT
case. With [charge integration split at intrinsic drain–source
reversals](../../../models/bsim4/README.md), this run reached 6 ns.
The rise and fall differed from the finer ngspice grid by −0.42 fs
and +1.12 fs respectively. Append `--tight` to the second check to replay
`low=1.2V t.maxstep=5ps t.atol=100nV t.rtol=2e-5` and require agreement
with both the ordinary refinement and the raw reference.
