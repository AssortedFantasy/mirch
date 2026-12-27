# What would make you choose differently?

A useful comparison starts with the consequence of getting the answer
wrong. Consider three requests about an inverter.

| Request | What would settle it? | What to return |
| --- | --- | --- |
| How long is the delay? | An estimate precise enough for its next use. | Delay, event definition, uncertainty and its basis. |
| Will it fit in 200 ps? | The upper estimate clears the limit including reserve at every required condition, or a lower estimate exceeds it somewhere. | Headroom and the limiting or failing corner. List any missing cases. |
| Is B enough faster to justify a layout change? | A lower estimate of A's delay minus B's exceeds the improvement that would pay for the change. | The difference, numerical and model allowances, and which assumption could change the choice. |

The [comparison tool](README.md) can combine one-sided limits with a
comparison between designs. The
[SKY130 corner study](../pdk/README.md#which-load-fits-a-200-ps-delay-target)
also exercises the second. The larger design space below is proposed work.

## How much precision to ask for

If rerouting costs 2 ps, ask for more than 2 ps of savings. If 2 ps is only
an estimate, put the uncertain part in a separate allowance. If you can
afford to lose 2 ps to save energy, the timing goal is a **constraint**.
An instruction to minimize timing by 2 ps would reject some useful designs.
In that situation I would first test timing feasibility, then compare energy
among feasible choices. A borderline timing candidate still matters if its
energy could beat the leader. A threshold with an explicit reserve is more
useful here than a weighted sum that might quietly trade away a hard limit.

A user who knows only the desired ordering can request a zero margin.
That can be expensive. When two estimates are indistinguishable, say what
is missing. More solver work may resolve numerical overlap. It cannot
establish that an unmeasured parasitic is small enough.

Separate three different quantities in the interface.

- **Margin** is the smallest improvement worth acting on. It belongs to the
  designer.
- **Numerical allowance** describes what the solver has established or
  estimated. Label an observed refinement change differently from a bound.
  Estimating a crossing time from a voltage error needs a lower bound on
  slope throughout a bracket. A flat or grazing threshold can defeat the
  estimate. A second pulse can invalidate the event identity altogether.
- **Model allowance** describes the remaining discrepancy between equations
  and hardware. Two designs with 1 fs of uncertainty each might differ by
  an additional 2 fs. They might also share almost the same displacement.
  Demonstrating cancellation needs evidence, such as a paired sensitivity
  to the shared parameter. Assuming independence, perfect correlation or
  that two simulators have independent device equations can all mislead.

## When the answers conflict

Identify the event before debating a decimal place. Here a wider transistor
wins by 2.03 ns or loses by 4.78 ps depending on which fall is timed.

```sh
out/mirch compare bench/session/which_transition.cir --vary Mpass.w 500n 1.5u \
  --minimize first 1ps --minimize response 1ps
```

The [earlier pulse](../session/which_transition.md) is a functional failure.
Both measurements are numerically sensible. A future timing operation should
name the launch, acceptable response interval and required quiet behavior
together. It should check for extra transitions or request an explicit event
choice before ranking candidates.

For the [inverter load reversal](README.md#a-physical-check-on-both-signs),
there is one intended transition and a physical argument for the sign. A
coarse contradiction disqualifies that approximation for this question.
Keep its sign and the reversal in the report. A flip entirely inside the
margin can leave the engineering decision unchanged. A flip outside it
requires new evidence. The current tool uses the last two changes in each
design, including movements that cancel in the reported difference. A
large last movement keeps the empirical ranges overlapping. The preference
can return once the ranges separate. An agreement of successive levels
can still be wrong if both missed the same excursion.

For two independently refined methods whose credible ranges remain disjoint,
I would withhold selection. Reconcile initial conditions, models, terminals,
measurement conventions and sample locations. Then look for a violated
conservation law, a limiting case, a residual in the original equations or a
third method that explains the discrepancy. A vote can count the same bug
several times. The current tool compares levels of one chosen strategy. It
does not combine independent studies automatically.

## Three ways to spend less work

**Reason about the sign first.** On an isolated load, monotonicity can
exclude an entire family of improvements. The argument fails when an
additional gate-drain capacitor changes the shared drive. Keep an explicit
description of which couplings must be absent and verify it against the
elaborated circuit. A sign alone may answer a zero-margin question. A
2 ps margin still needs quantitative evidence.

**Solve the change directly.** Suppose A and B share the input trajectory
to a capacitor. Write `CA vA′ = F(t,vA)`, `CB = CA + ΔC`, and
`d = vB − vA`. Subtracting the equations gives

```text
CB d′ = F(t,vA+d) − F(t,vA) − ΔC vA′.
```

This is an exact difference equation. Its forcing can be tiny even at a
large signal swing. In one polynomial MOS region, factor the current
difference by d to avoid subtracting almost equal currents. At a region
boundary evaluate the correct pieces. Propagate uncertainty in the shared
trajectory into the difference, then check the reconstructed A and B
balances separately. A loose shared trajectory may move both answers
together and still put their difference on the wrong side of a limit.
In a coupled design the changed region must expand whenever a boundary
current or displacement charge changes beyond its allocated allowance.

**Ask which candidate could change the decision.** A costly all-corner run
can often end for one candidate after a single credible failure. A passing
candidate still needs evidence for every required corner. An optimizer
could start each competitor at the incumbent's most constraining corner,
reuse its operating point when safe, and tighten only comparisons whose
uncertainty overlaps a spec or the incumbent. The limit is an adversarial
population of genuine near ties. The [tied sweep](README.md#when-early-exclusion-saves-work)
already shows the price in one small example.

The user should be able to keep the same question as the implementation
moves among these approaches. Keep method selection, rejected assumptions,
controls and replay data available for investigation. Keep solver strategy
names out of the question a designer has to write.
