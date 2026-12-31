# Open research questions

What would you simulate if you could afford one more order of magnitude?
Pick a question that would change a design. Start small enough to work out
the answer another way. Then see how much of the simulation you can eliminate.

| Where to start | One thing we would love to know |
|---|---|
| [Measurements](#measurements) | Can a deadline tell the integrator where to spend time? |
| [Memory and logic](#memory-and-logic) | Can writing one bit cost as little as disturbing its neighbors? |
| [Interconnect](#interconnect) | Which input history produces the worst echo? |
| [Power and heat](#power-and-heat) | Which part fails a million cycles after the load changes? |
| [Analog and RF](#analog-and-rf) | Can two converged spectra miss the same pulse? |
| [Models and uncertainty](#models-and-uncertainty) | Which new observation would settle a design dispute? |
| [Design scripts](#design-scripts) | What can we safely reuse after a designer changes one line? |
| [Engineering handoffs](#engineering-handoffs) | Can a new engineer discover an improvement and get someone else to verify it? |
| [Computation](#computation) | Can radically different solvers share an electrical boundary? |

Run `python3 tools/guide.py Q31` for one question and the evidence behind it.
Bring a new circuit or a different approach to an existing problem.
Some studies need [process cards](pdk.md). This first one works offline.

## Try a question now

A falling bus voltage pulls down a nearby node called `a`. A transistor
called `Mp0` keeps pulling it back up. Will the node dip through 0.9 V
before it recovers? Run this from the repository root.

```sh
make -s -j4 out/mirch
for width in .913u .91316u .91315u
do
  out/mirch --disturb .9 --watch examples/disturb/sharing.watch \
    examples/disturb/sharing.cir "Mp0.w=$width"
done
```

On this [synthetic circuit](../examples/disturb/sharing.cir) the final
command exited with status 1 in our trial. The solver couldn't resolve a
crossing. Check the JSON on your build. Here's what we found by integrating
the equations independently.

| Width in µm | Mirch result | How far `a` falls past 0.9 V in the independent calculation |
|---|---|---|
| 0.913 | Crossing, then recovery | +52.45 µV |
| 0.91316 | Clear | −2.13 µV |
| 0.91315 | `E_UNRESOLVED` | +1.28 µV |

<details>
<summary>Reproduce the independent calculation</summary>

The [reference solver](../bench/disturb/README.md) integrates the fixed
model equations by fourth-order Runge–Kutta. Both grids include the end of
the bus ramp at 120 ps. The signs agree under refinement.
Both grids could miss a peak between corners. The tiny width edits test
numerical classification and say nothing about fabrication precision.

```sh
c++ -O3 -std=c++20 bench/disturb/reference.cpp -o out/frontier-rk4
PYTHONPATH=bench/disturb python3 - <<'PY'
from pathlib import Path
from reference import rk4

deck = Path("examples/disturb/sharing.cir").read_text()
watch = Path("examples/disturb/sharing.watch").read_text().split()
assert deck.count("w=0.4u") == 1 and "Mp0 a 0 dd dd pdev w=0.4u" in deck
for width in (".913u", ".91316u", ".91315u"):
    case = deck.replace("w=0.4u", "w=" + width)
    for step_ps in (0.0005, 0.00025):
        rows = rk4(case, watch, "out/frontier-rk4", step_ps)
        minimum = rows["a"].start - rows["a"].peak
        pulses = {node: row.pulses for node, row in rows.items()}
        print(width, step_ps, (0.9 - minimum) * 1e6, "uV", pulses)
PY
```

</details>

**Your move.** Can you decide the last case by bounding the change in
charge on either side of that ramp corner? Now try the
[smooth pulse between corners](../bench/disturb/README.md) where the
same trick may fail. A fast method that correctly declines the second
problem is worth investigating. A tiny circuit that makes it falsely
report clear is worth publishing too.

## Measurements

### Q01 Can a deadline choose the time steps?

Ask whether the [comparator](../bench/pdk/HELDOUT.md) decides in time.
Begin with a [small latch](../bench/analog/README.md). Compare propagating
the influence of the deadline backward through the trajectory with
propagating bounds on the voltage difference forward. Reduce the input
imbalance until an earlier edge appears or disappears. Which method warns
first? A derivative evaluated at the selected edge can miss a new one.

### Q02 Which rail voltage did we pay to resolve?

Run the [package burst](../bench/unfamiliar/README.md) twice. First request
only the extrema of the supply **minus** the local ground at each instant.
Then request the extrema of each rail too. Compare uniform refinement with
separate error estimates for common and differential motion. Change return
inductance until cancellation weakens. Keep the cheapest settings that
answer the first question and show exactly where they fail the second.

### Q03 Can a meter spend less work than a waveform?

[Supply charge](../tests/stage_charge/README.md) over a whole run is a
start. Ask for charge in a moving window that cuts a switching edge in
two. Compare integrating the current with reconstructing net charge from
device storage and conduction. Move the window through a sign reversal.
Measure absolute error on the near-zero result and account for work spent
locating the boundaries.

### Q04 Which side of a jump belongs to the measurement?

A [continuous current ramp](../tests/corner/README.md) can create a voltage
jump. Put a saturating inductor in its place. Derive the two limiting
voltages from flux and try to recover them from the circuit constraints.
Slide the start of the crossing window from just before the jump to just
after. Save the smallest deck where shrinking the step still produces a
convincing transition at the wrong time.

### Q05 Can we stop once a result looks settled?

The [amplifier](../bench/unfamiliar/README.md) can return inside a band
and leave it again. Start with [two known poles](research/analog.md).
Compare an envelope for all future extrema with checking individual
turning points. Add a weak, slow mode. How small can its amplitude get
while still changing the last exit time? Give a stopping rule or two
traces it cannot distinguish within its error budget.
Repeat the decision on the [loaded TL072](../bench/macromodel/README.md)
with its published model, then change the load.

## Memory and logic

### Q06 How much of a memory must wake up for one write?

Take [four SRAM cells](../bench/sram/README.md). Give one an unequal
load, add a resistive wordline, then share the supply through a resistor.
Pit exact grouping of identical cells against a bound on currents flowing
into each quiet block. Check internal excursions as well as the written
bit. Grow the array one row at a time and find the first physical effect
that forces the whole array back into the solve.

### Q07 Can a read disturb a bit three reads later?

Repeat the [half-select experiment](../bench/sram/README.md) with unequal
gaps between reads. Compute a set of states that returns inside itself
after each read, or search backward from a wrong bit for the shortest
sequence that reaches it. Check the continuous motion between reads.
A failing sequence should replay from the stated initial voltages with
every read individually safe from the pristine state.

### Q08 Which FPGA path is actually critical?

Give two [routing paths](../bench/fpga/README.md) different wire lengths
and a [shared configuration cell](../bench/pdk/SELECT.md). Vary which
neighboring tracks switch, then add supply impedance. Compare a fixed
select voltage, a reduced electrical load and the whole cell. Look for
a path reversal while the stored bit stays high. Keep configuration,
sizing and search in the calling script. Mirch supplies the measurements.

### Q09 Does every bit have to settle at the same time?

For the [multiplier](../bench/logic/README.md), compute the entire set
of strobe times meeting setup and hold for every bit. Compare intersecting
valid intervals with looking only for the next bit that rules a candidate
out. Change the input skew until the safe set splits. Preserve the
voltage traces that show why reporting a single earliest time can mislead
a caller who samples later.

### Q10 Can a schematic predict which extracted pulse vanishes?

Use the [ASAP7 mux pair](../examples/asap7/README.md). Vary input slew
and plateau independently. Add parasitic elements back in groups or rank
their effect using sensitivities. Which smallest group moves the output
across the receiver threshold? Test whether the same explanation survives
a second corner and the opposite input pin. A disappearing event makes a
delay-only comparison incomplete.

## Interconnect

### Q11 How far can one broken symmetry travel?

On [two coupled wires](../bench/ac/neighbor.md#find-one-load-that-works-at-both-frequencies)
with an extra 3.3 kΩ termination, 31 of 256 loads met both receiver limits
at 1 and 2 kHz. None passed after adding 1 kΩ at the quiet driver.

Move the edit inside a [wire array](../bench/extracted/README.md). Double
one tap capacitance. Can a small set of ports correct the symmetric
solution? Compare with solving locally and bounding the effect outside.
Scatter further edits, then cluster them. When is a fresh solve cheaper
at the same peak error?

### Q12 Can a trillion-section ladder contain a defect you can see?

Move one load through the [repeated AC ladder](../lab/cascade/README.md).
With only two accessible probes and a finite voltage error, which locations
can you distinguish? Try interval subdivision against a direct inverse
of the repeated section response. Produce two distant defects that look
identical within budget, then choose one more frequency that separates them.

### Q13 Which bit pattern builds the largest echo?

The [history experiment](../lab/channel/README.md) bounds a sample over
arbitrarily long inputs. Let the receiver phase vary over an aperture.
Can the same history win at every phase? Compare partitioning the phase
range with bounding the remaining reflected energy. Enumerate short words
first. For a longer claim, give a realizable word and the gap between its
peak and the best upper bound you have.

### Q14 When do two harmless aggressors become dangerous?

Start with the [skew example](../tests/skew/README.md) and a third driver.
Tie all three delays to two physical clock paths. Compare independent delay
boxes with a search over the shared clocks. Check every alleged violation
by reconstructing actual launches. Identify the cost of ignoring correlation
in millivolts of false alarm. Can sampling just the box corners also miss
a legal pulse in the interior?

### Q15 Can a channel fit invent a signal before launch?

In the [synthetic two-port](research/integrity.md), a delay and an advance
can agree on the entire sampled frequency grid. Compare fitting the delay
explicitly with fitting all of the response by poles. Select one extra
frequency that distinguishes the two hypotheses despite measurement
error. State the range of delays assumed and test a passive load that
reflects the signal back through the fit. Compare the [channel checks](../tests/channel_fit/README.md)
and the [early arrival case](history/channel_fit.md#can-the-receiver-switch-before-flight).

## Power and heat

### Q16 Can startup predict a current imbalance much later?

The [parallel diodes](../bench/verify/sharing.md) begin near equal sharing.
Estimate growth of a tiny temperature difference from the linearized
thermal equations. Compare with tracing equilibria as the ballast changes.
Move toward the boundary where the crossing recedes beyond the original
run. Can you separate delayed overload from an imbalance that never grows
large enough under this model? The [linear growth check](../tests/transient/README.md#error-controls-and-failure-cases)
can return `E_GROWTH` for a disagreement with modal evolution. Its
small linear scope excludes the nonlinear thermal example here.

### Q17 Which cycle can you afford to skip?

Introduce a current limit in the [feedback converter](../lab/converter/README.md).
Compare jumping many periods with a linearized return map against enclosing
the states from which the limit cannot engage. Time the search for the
first affected cycle. Place a load step near that boundary. One missed
limit event can change the sequence of every later switching decision.

### Q18 Where did the energy go when the switch opened?

Add a finite series resistor between two capacitors at different initial
voltages. Close the connection for many time constants, then open it.
Independently integrate resistor loss and compare with the drop in stored
energy. Shrink resistance and move the opening into the discharge
transient. Can [charge accounting](../lab/charge/README.md) catch an integrator
that gets the final voltages right while losing the dissipation pulse?

### Q19 Which fault can defeat a tolerance guarantee?

Combine a [movable wire leak](../bench/fault/wires.md) with
[independent resistor tolerances](../bench/tolerance/README.md). Start
with a divider and add a bridge forming a loop. Compare maximizing over
fault location first with bounding both uncertainties together. Find a
load where the nominal worst location moves under tolerance. Supply a
specific location and resistor assignment for every claimed violation.

### Q20 How much can a transformer test tell us about inrush?

The [transformer study](../bench/magnetics/README.md) admits models with
different startup currents. Add one low-energy measurement of your choice.
Which range of nonlinear flux laws is still consistent with it? Propagate
that range over switch closing phase, or construct a pair of laws that
agree with the added test and disagree on the first current peak. State
what you assumed about the initial magnetic state.

## Analog and RF

### Q21 Can a mixer hide a spur on every grid you tried?

The [harmonic balance tests](../tests/rf/README.md) include a pulse that
falls between phase samples. Give the transistor two conduction intervals,
one broad enough to sample and one easy to miss. Compare adaptive phase
integration with solving explicitly for conduction boundaries. Rotate
the input phases and check the complex spur against independent integration
over the conducting arcs. The [order check](../tests/rf/README.md#does-the-requested-spur-move-with-harmonic-order)
can reject a truncated solution with `E_HB_ORDER`. What could both orders miss?

### Q22 Can a periodic answer be physically unreachable?

Start with the [high-Q resonator](../tests/rf/resonator.cir), then add
a nonlinear capacitance. Sweep the drive both ways while following
periodic solutions. Perturb each one and track whether deviations grow
over successive periods. Where does direct startup disagree with a small
residual in harmonic balance? Preserve the drive history needed to reach each
observed branch.

### Q23 When is input noise finite but impossible to resolve?

Unbalance one resistor in the [twin-T notch](../bench/first_use/notch.md)
until an exact zero becomes a very deep minimum. Compare bounding the
distance of transfer zeros from the frequency axis with adaptively
integrating the noise spectrum. Vary component precision. Can the caller
distinguish a divergent integral, a huge finite one and one the input
precision leaves undecided?

### Q24 Can correlated noise change the best component to replace?

Add a common random source to the two arms of a
[noise experiment](../bench/noise/README.md). Compare explicit shared
circuit sources with propagating a covariance matrix through the adjoint.
A balanced differential output should reject equal contributions. Break
the symmetry with a stray capacitance. Identify a case where ranking
sources as independent gives the wrong intervention and explain what
muting one contribution physically means.

### Q25 Can an instrument resolve the voltage across one tiny contact?

The [contact tests](../bench/verify/sharing.md#a-cold-contact-can-hide-the-ac-return)
stress the difference between two large voltages. On a
[near-zero AC bridge](../bench/ac/null.md), rounding the conductances alone
can lose the sign needed for a trim. Small RC bridges now recover the
signal with a bounded forest expansion. Can branch voltages and currents
give the same accuracy on large loaded bridges and active circuits?
Reverse the probes. Check the exact null and the smallest detuning separately.

## Models and uncertainty

### Q26 Which single extra measurement buys the most information?

Two [hidden networks](../lab/observability/README.md) can agree at all
accessible pins. Add uncertainty in both applied load and measured
voltage. Choose two loads to minimize the largest range of hidden DC
voltages still possible. Can an adaptive second choice beat a fixed pair?
Try producing an indistinguishable pair of circuits to put a lower bound
on what any such experiment could learn.

### Q27 Does a width edit change the equations under your feet?

Walk a [SKY130 device](../bench/pdk/SKYFAMILY.md) through a geometry bin
boundary in both directions. Compare the effective dimensions, model
identity and terminal currents under a parameter expression, a decimal
literal and a direct override. Try exact decimal bounds against deliberate
rounding in the source dialect. Shrink any mismatch to one card selection
and one terminal measurement.

### Q28 How do you bring one more device family into reach?

Pick an effect omitted by a [process adapter](pdk.md), such as geometry
dependence in the [IHP example](../bench/ihp/README.md). Identify one
circuit decision sensitive to the effect. Compare evaluating the original
wrapper per geometry with generating a reusable family. Vary geometry,
bias and temperature independently. Separate agreement on parameters,
agreement on equations and agreement on the final measurements.

### Q29 How robust is a result to a model translation?

Take an [academic bulk card](../bench/academic/README.md) with a historical
equation revision. Locate a revision-sensitive term and design a bias sweep
that isolates it. Can a fit match DC and still miss switching charge?
Check with an implementation of the intended revision where available.
Two engines sharing a compatibility mapping can test integration while
leaving fidelity to the original revision open.

### Q30 How many rare failures could our sample have missed?

Give the [regenerative latch](../tests/prebias/README.md) a stated
synthetic distribution of correlated device offsets. Start with two
variables so direct quadrature is possible. Compare sampling near the
decision boundary with stratifying by initial state. Report uncertainty
on the failure rate and bound the effect of unresolved solves by counting
them both ways. Try adding a second, disconnected region of failures.

## Design scripts

### Q31 What would a script need to recognize the same edge after an edit?

**Known so far.** A [width change](../bench/session/which_transition.md)
lets a 62 ps glitch through. Even the first rise
[after launch](../bench/session/which_transition.md#what-if-the-false-pulse-comes-after-launch)
can favor the only design that misses the capture requirement.

**Still open.** Move just the launch in [this circuit](../bench/session/after_launch.mi).
When does following the launch select a different edge from checking the
receiver window? Show how a caller could tell which edge it measured.
Keep a missing crossing distinct from an unresolved solve.

### Q32 Can a derivative warn that it is about to stop applying?

The [AC adjoint](../src/ac_sensitivity.cpp) gives a local slope. Even its
sign can mislead when the [crossover moves](../bench/gradients/README.md#can-a-fixed-frequency-derivative-get-the-sign-wrong).
Try the same test with two competing edges. Can a script bound how far
to trust a [delay gradient](../bench/gradients/README.md) from curvature or
edge separation? Save the first failed prediction and the edit where the
script should have requested a fresh solve.

### Q33 What survives an interruption between two design edits?

Start a [resumable study](../tools/study.md), interrupt it, then change
an included library while preserving its length. Compare resuming from
the captured inputs with rebuilding from live files. Change the requested
observations and undo the edit. Identify the smallest record a new worker
needs to explain any difference, including cases that never produced a
measurement.

### Q34 How much of a tradeoff curve needs a full solve?

An amplifier passed a sampled 0.5 dB peaking limit until
[one extra sample](comparison.md#one-more-ac-point) at 11.4 MHz exposed a violation.
Can a host script decide which near misses to refine before ranking edits?
Try bounding [delay and supply energy](../bench/decision/README.md) over a
grid of sizes and loads. Check the full grid with one extra corner. Did
the shortcut lose a design that was best for at least one deadline?
Include the cost of checking close calls.

### Q35 Can a newcomer recover the electrical intent of an inherited deck?

**Known so far.** With [two measurements](../tests/import_spice/second.cir)
or [one trigger and target](../tests/import_spice/second-pair.cir), the
[importer](../tools/import_spice/README.md#carry-a-rise-time-through-a-refactor)
preserves the second rise. From 20% to 80% it takes 2.4 ns. The first rise
would give 0.6 ns.

**Still open.** Let the first ramp touch the lower threshold and turn
back. Give another reader only the deck, CLI and documentation. Can they
tell which event counts? Repeat at the output of an RC filter, where the
node voltage depends on the solve. Save the first ambiguous result.

## Computation

### Q36 Can a passive mesh and a switching block use different clocks?

Join a [quiet RC region](research/multirate.md) to one switching gate.
Compare iterating on boundary waveforms with replacing the mesh by a
passive reduced model. Increase coupling until each fails. Account for
energy and charge exchanged over the interval as well as both peak
voltages. Seek the smallest example with zero net exchanged charge and
a damaging internal excursion.

### Q37 When does a local edit require a global factorization?

**Known so far.** On [two coupled wires](../bench/session/README.md),
reusing the port response saved time across 256 load edits. Adding a
bridge and undoing it [cost more than solving fresh](../bench/ac/neighbor.md#when-reuse-pays)
in the same trial.

**Still open.** Move the bridge inward. When is it worth preparing more
ports? Compare low-rank updates with a [fresh factorization](../bench/linear/README.md).
Force a pivot change and time the script including rejected updates.

### Q38 Which repeated device evaluations can we prove unnecessary?

A [half-microvolt edit](../bench/compiler_jit/README.md) defeats a test
based on current alone. Try enclosing current **and** charge over a bias
region or splitting that region along known model boundaries. Compare with
exact evaluation at every step. Can a small terminal error still spoil
the answer after time discretization? Keep the bias pair, integration
step and affected circuit measurement together.

### Q39 Could a thousand related designs finish before the slowest one does today?

Batch [width sweeps](../bench/session/sizing.md) by shared topology, then
by estimated Newton work. Mix easy DC points with ones near a change of
state. Start on a few CPU cores. A GPU comparison can come later. Measure
time to first result, time to all results and memory including transfers
and setup. Replay every outlier independently to expose a batch that
converged to the wrong branch.

### Q40 How would you break a solver that passes every public example?

Choose an engineering decision missing from the [existing evidence](evidence.md).
Write the circuit, expected outcome, allowed errors and one edit that
reverses the decision before running Mirch. Use a different representation
for the [independent check](../bench/verify/README.md). Intentionally damage
one answer to test the judge. After revealing the case, preserve it as a
regression and describe what a genuinely new trial would have to change.

## Engineering handoffs

### Q41 Can a new engineer improve a design without its author?

**Known so far.** A second engineer [checked the repair](../bench/handoff/replay/independent.md)
for the [reset problem](../bench/handoff/README.md). All 32 specified corners
passed. The ideal rail absorbed up to 1.42 mA.

**Still open.** Sketch a rail that can sink less current. How short an
interruption still resets the board? Give the next engineer enough to
check the new limit from the files alone.

### Q42 What is the most valuable candidate nobody simulated?

At [12 fF on one lane](../bench/pdk/SELECT.md#what-if-one-lane-has-a-longer-route),
all six uniform switch sizes missed the 440 ps deadline. Widening just
the loaded lane passed all 120 simultaneous traffic patterns under the
stated symmetry. Can a host script find the fix from a near miss? Break
the symmetry with unequal arrival times and count the work needed to
verify the new winner.

### Q43 Which physical change would reverse a post-layout failure?

Compare [coupled SPEF wires](../bench/spef/README.md) with the same nets
cut at the victim boundary. Does the decision survive a neighbor switching?

Start with [schematic and extracted cells](../examples/asap7/README.md).
A local derivative picks out the most sensitive parasitic. Can you
actually change that capacitance without changing coupling, resistance
or the driver load? Try a realizable wiring intervention, repeat extraction
if available and check another receiver. Keep discrete fin counts discrete
when testing alternatives. Find a case where a sensitivity ranking sends
the engineer to the wrong fix.

### Q44 What can a designer learn with one more measurement?

Two transformer models fit the same terminal data and disagree on
[startup current](../bench/magnetics/README.md). What would distinguish
them within the available bandwidth and resolution? Try a different
initial flux or source impedance. Then include the instrument in the
circuit. Could loading it change which explanation you would accept?

### Q45 How much evidence survives a change of scale?

On [four SKY130 edits](../bench/pdk/concurrency.md), one four-CPU solver
gave the first answer soonest. Four single-CPU solvers finished the sweep
first. Repeat with a second user running a different circuit. Measure tail
latency, energy and completed designs per hour including setup, failures
and verification. Can one user's speedup turn into a slowdown for both?

## What makes a result worth keeping?

A reproducible limit can save the next team months. Show the assumption,
a case where it works, the smallest change that breaks it and what you
would try instead. Distinguish a failed implementation from a limit on an
entire method. For a speed claim, [measure the whole script](experiments.md)
at matched error, including failures, setup and fallbacks.

Keep the question ID when the evidence changes. Link the replay from
the question and say which experiment could still change the answer.
See the [roadmap](roadmap.md) for related work and
[counterfactuals](counterfactuals.md) for assumptions worth challenging.
