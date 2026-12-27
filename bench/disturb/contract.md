# First quiet crossing

The detector sees a circuit and an unordered list of **all** quiet nodes.
It receives no expected values, edited node names, prior-run results or
activity annotations. In the 32-cell challenge each cell contributes a
keeper node and an inverter output. Both count. Watch all 64 through 700 ps.

- Start from the operating point. A node initially above 0.9 V must fall to
  0.9 V to count. A low node must rise to 0.9 V. Ignore rail overshoots.
- Report the first crossing node, crossing time, first return time and the
  largest directed excursion from its own starting point over the full
  interval, including the time of that peak. A late larger glitch on
  another node cannot replace the first one.
- For a clear result, report the node with the largest directed excursion
  and that peak's magnitude and time. Every test node has an initial rail
  of either 0 or 1.8 V. A cleared decision is specific to the model,
  stimulus, thresholds and analysis window.
- Require the correct classification and node. Absolute budgets are
  **1 ps** for entry and return, **1 mV** for peak magnitude and **2 ps**
  for peak time. If the entire pulse is shorter than the time budget,
  both crossings must still exist in the correct order. Reject missing,
  nonfinite or failed results and cases where reference refinement cannot
  resolve which node won.
- Compare the full sequence at a common setting. No timing win is eligible
  unless every measurement in every repetition passes. Retain the failed
  settings and the largest normalized error. Include input generation,
  process launch, parsing, solving, output consumption and shutdown.

## Holdout

Before the first detector run, the 12 challenge decks and watch lists at
32 cells, 5 ps maximum step and relative tolerance 0.0001 had combined
SHA-256 `f39cc597a3866730c7429420808864c2ed4c71e8dad8a3a04ef655ffa6a7ae39`.
Hash each trial's name, a NUL byte, native deck, a NUL byte and the
newline-terminated watch list in sequence order. A separate development
example was available to the implementer. Any later tuning on revealed
cases is a regression result.
