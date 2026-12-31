# Transient analysis

For a [native circuit](native.md) decide what happens before time zero.
A DC hint can choose a branch. An imposed initial charge changes the
physical experiment. Check the [measurements](measure.md) against a
smaller step and compare with the [saved waveform](trace.md) from the
same run.

## DC hints

Use `.nodeset` to guide the DC search in a circuit with multiple operating
points. For example, try the [cross-coupled inverters](../tests/prebias/nodeset.cir).

```text
.nodeset v(q)=.1 v(qb)=.9
.op
.measure bit v(qb,q)
```

The initial nonlinear solve pulls each named node toward its hint through
1 Ω. Mirch removes those pulls before solving and checking the original
equations. If this seed solve stalls, Newton tries the voltage guesses
directly. There is no current ramp or clamp at time zero. A hint can
select a different equilibrium, including an unstable one. Check both
node voltages and try the opposite hints before assuming a stored bit.

Hints apply to DC bias, including `bias`, `.op`, small-signal bias and
`.tran init=op`. List each non-ground node once, on one or more cards.
Use explicit instances and choose one startup procedure. Combining
`.nodeset` with `.parallel`, `init=given` or `.prebias` is an error.
Inspect the requested voltages with `--inspect`, `--record` or
`stats.nodeset`. The solved voltages are available through measurements.

## Transient steps and initial state

SDIRK2 compensates the rounding of an internal stage time on a sine
drive. In a high-gain loop the tiny voltage error near a late zero
crossing can otherwise look like a current that grows as the step
shrinks. The [feedback regression](../tests/transient/check.py) compares
the positive and negative peaks with the closed-loop transfer function.
Newton corrections use the requested source increment at the intermediate
stage. This prevents repeated sub-ulp corrections from creating a false
displacement current near cancellation. The [periodic diode test](../tests/pss/check.py)
checks the mean source current against independent junction quadrature.

Both native and `--legacy` decks accept
`.tran TSTEP TSTOP [TSTART [TMAX]] [UIC]`. All times are in seconds.
For example, `.tran 10n 5u 1u 2n` starts integration at zero, saves from
1 µs through 5 µs and limits adaptive steps to 2 ns. Without TMAX the
limit is `min(TSTEP, (TSTOP - TSTART)/50)`. TSTEP and TMAX must be
positive, and `0 <= TSTART < TSTOP`. The trace records accepted samples
on their actual time grid. An explicit `--trace-window` replaces the
default trace window. Measurements must lie inside the saved interval.
Inspect `tstep`, `tstart`, `stop` and `maxstep` with `--inspect`.

Transient `init=op` starts at the operating point. If internal level-1
MOS stack nodes with storage in strict cutoff have undetermined voltages, Mirch assumes
[zero initial net charge](../tests/stack_start/README.md) on those
nodes. It solves the coupled capacitance equations and reports the
assumption and initial voltages in `stats.stack_start`. This adds no
leakage. A resistive load on the output is allowed. The free node itself
must have no DC loads and cannot drive another gate. Use prebias to test
a different charge history.

For an [ideal pair without midpoint storage](../tests/stack_start/README.md#no-midpoint-storage),
Mirch can still calculate the output. It solves the midpoint current
balance at each trial. `stats.dc_floating` names the nodes with an
undetermined starting voltage and `stats.stack_gauge` records the
convention. Even when a loaded gate converges at the edge of cutoff,
Mirch checks for an interval of zero-current solutions with the external
voltages held fixed. An explicit midpoint voltage measurement or all-node trace
requires a physical model that determines the voltage.

With `init=given`,
C and L use their stated initial voltage and current, defaulting to zero.
The initial solve imposes these constraints, including consistency around
capacitor loops. Device `ic=` fields require `init=given` or UIC.
Use a DC or prebias start for models with internal charge.

```text
Vrail vdd 0 1
Rleak out 0 1k
Chold vdd out 1n
.ic v(out)=.9
.tran 10n 5u
.measure start v(out) at=0
.measure sample v(out) at=1u
```

With `.ic`, Mirch clamps the named nodes for the DC solve. At time zero
it releases those clamps, holds the solved capacitor voltages and
inductor currents, then solves for the remaining voltages and currents.
The sample at zero reads the released circuit. The preceding clamp
currents are in `stats.ic.clamps[].amps_to_ground`. Instant release uses
the same charge checks as an event. For example, a diode with series
resistance can change its pad voltage while retaining its solved junction
voltage. Use a finite `.prebias` ramp if an ideal release would require
an impulse. Instant release does not support delay
lines, discrete switches, `.parallel`, sensitivity or a simultaneous
`.prebias` card.

**UIC changes the stored charge.** In this [hold circuit](../tests/native_tran/README.md)
the output starts at 0.9 V. Append `UIC` and it starts at **1.9 V**.
With UIC or `init=given`, Mirch skips DC and uses `.ic` to assign each
explicit capacitor's first terminal voltage minus its second. Unspecified
terminal voltages start at zero for this calculation. The capacitor
therefore holds −0.9 V when the 1 V source sets its first terminal.
Use `.ic v(vdd)=1 v(out)=.9` to specify both. Give each non-ground
node once. Under UIC, each named node needs an explicit capacitor,
and supplying both `.ic` and device `ic=` for the same capacitor is an
error.

You can edit the starting voltage or current in a native transient with
`init=given`. Set `Cstore.ic=1.6` for +1.6 V from its first terminal to
its second, or `L1.ic=-3m` for −3 mA in the same reference direction.
The edit can replace an explicit value or the implicit zero. It also
works on a moving capacitor. A frozen stream restores the deck value on
the next row without that edit. Checked `.mi` designs put the initial
state in the [experiment](language.md).

Try a [lossless tank](../tests/cases/lc.cir) starting with 0.5 V and
−2 mA. A quarter cycle later the initial voltage alone sets the current.
Look for 5 mA, equal to 0.5 V times √(C/L).

```sh
out/mirch run tests/cases/lc.cir C1.ic=0.5 L1.ic=-2m
```

For example, prepare a [bipolar latch](../tests/prebias/bipolar.cir)
with the following transient settings.

```text
.tran to=100n init=prebias
.prebias v(q)=1.8 v(qb)=0.1 current_ramp=1n
```

The ordinary DC solve temporarily clamps each named node to its voltage.
The model evaluates its own stored charge at that bias. From time zero,
each clamp supplies its solved **current** ramping linearly to zero at
`current_ramp`. Node voltages are free to move throughout the ramp. The
ramp duration must be positive and shorter than the transient. Every
source, observation and integral uses the original time axis. Inspect
`stats.prebias.clamps[].amps_to_ground` for the signed initial currents.
See [limits and checks](../tests/prebias/README.md).

The default `method=auto` tries structural solvers first. For ordinary
numerical integration it selects [projected charge BDF](../tests/bdf/README.md)
on eligible driven networks with capacitive storage. These include
mixed-model CMOS, capacitively loaded BSIM4 or level-1 CMOS released
by `.ic` with fixed RC and DC supplies, single-polarity BSIM4 networks
with sinusoidally driven gates, level-1 MOS converters, rectifiers with
junction storage, and some analog amplifiers and samplers.
Resistively driven [coupled RC networks](../bench/spef/README.md) with
positive shunts on both ends of each coupling capacitor can also use BDF.
Smooth nonlinear behavioral RC feedback can qualify even with
`init=given` when current laws drive independent capacitor states.
There is no device count threshold. The [selection rules](../tests/bdf/README.md#automatic-selection)
retain SDIRK2 for certain winding modes and directly driven bipolar or
JFET networks without a SIN drive outside CMOS. Bipolar networks can
use BDF with current drive, resistively isolated voltage drive or
series contacts on all transistors. With only intrinsic BJT storage,
resistors and independent DC or undelayed SIN drives, a sinusoidal
input can also drive a junction directly. Tightening either error tolerance on
a driven compact CMOS chain leaves it on BDF.
Use `--explain` or inspect `stats.method` and `stats.dispatch` on a
direct integration. Pin `method=sdirk2`, `method=bdf` or `method=trap` in
`.tran`, or append e.g. `tran.method=trap` to an existing run. Trapezoidal
integration can reduce damping in resonators. Check for numerical ringing.
These choices bypass structural shortcuts and reject incompatible options.
`--generic` skips shortcuts while still allowing automatic integration
method selection. Use `--profile` to time the general path.

For [periodic steady state](shooting.md), run a transient experiment
with `mirch pss`. Give the drive period or select a rising crossing to
solve a free oscillator's period. For example,
`out/mirch pss examples/pss/pwm.cir --period 2u --probe out` reports
the periodic ripple and mean.

For the adaptive solver,
`maxstep` caps the interval in seconds, `maxsteps` caps accepted steps
(default 1,000,000), `rtol` defaults to 1e−5 and `atol` to 1e−8 V.
Append `tran.maxsteps=10000` to a run to limit the work without editing
the deck. On `E_STEPS`, compare the time reached with the end of the
last input edge before increasing the limit. BDF, trap and SDIRK2 report
accepted and rejected counts and the range of the last 64 accepted step
sizes (or fewer for a smaller cap). The leading error test in this window
can identify a fast state. A large value relative to other tests does
not mean that the accepted step failed its tolerance.
The branch current allowance in A is 0.001 times the voltage allowance.
These controls guide local error. Check a critical measurement by
refining both step size and tolerance. Analytical paths have no time grid.

### SPICE options

```text
.options reltol=1e-5 vntol=1u abstol=1p method=gear
```

`.option` and `.options` accept one or more assignments. For transients
`reltol` sets `rtol`. Only the options card accepts `method=gear` as an
alias for projected charge BDF. Write `.tran to=5u method=bdf` or use
the override `tran.method=bdf`. This selects a method
family, with Mirch's own error control and order choices.

Use `vntol` in volts and `abstol` in amps. The solver uses one scale
with a current allowance of 0.001 A per volt. It sets `atol` in volts
to the smaller of `vntol` and `1000 * abstol`, using whichever was given
if only one was supplied. The example gives 1 nV and 1 pA. Read the
effective values with `--inspect`. Set each control in one place in
the deck. Command-line `tran.rtol`, `tran.atol` and `tran.method` still
override deck settings.

`temp` is an alias for `.temp` in °C. `tnom` supplies the default model
reference temperature in °C for diodes, bipolar transistors, JFETs,
EKV and BSIM4. A model's own `tnom` wins. A nondefault global `tnom`
is unsupported on level 1 MOS and OSDI cards. Unknown options and
`gmin` are errors. Where leakage matters, specify the physical current
path and its value on the intended terminals.
