# Does this node ever leave its voltage guard?

[The checker](prove.py) uses the resolved Mirch netlist to prove a voltage
bound for an entire set of initial states, input histories and process values.
It can also refute a bound with a charge imbalance. Neither conclusion needs
a sampled transient. Build Mirch first, then run from the repository root.

```sh
python3 lab/charge/prove.py tests/charge/nand.cir y --at-least .55 \
  --initial z=0:1 --cap-tol .1 --set Cy.c=75f
python3 lab/charge/prove.py tests/charge/nand.cir y --at-least .5 \
  --initial z=0:1 --cap-tol .1 --details
python3 tests/charge/check.py out/mirch
```

In [this NAND](../../tests/charge/nand.cir) the supply and both inputs
can sit indefinitely at identical voltages and currents with different
stored voltages on z. At 75 fF the first command proves **y ≥ 0.5510204 V**
for all initial z in [0,1] and independent ±10% capacitor errors. With the
original 10 fF the second proves **y dips below 0.5 V by 1.038 ns** at
nominal parameters and z initially zero. As an independent check, compare
`out/mirch --generic tests/charge/nand.cir hidden=0` and `hidden=.8`.
The sampled values at 1.1 ns are about 0.198 V and 1 V.

| JSON status | Exit | Interpretation |
|---|---:|---|
| `proved` | 0 | Every allowed trajectory satisfies the inclusive guard. |
| `violated` | 1 | The witness gives an allowed counterexample. |
| `inconclusive` | 2 | The proof did not decide, or the input is outside its scope. |

Use `--at-most` for an upper guard. `bound_V` reports a conservative bound
even when the guard fails. `bound_all_times` says whether that bound extends
past the deck's stop time. The witness concerns one allowed trajectory.
`--details` includes exact fractions, the included nodes or the voltage box,
and any witness. The inspection digest includes paths and device origins.

## Scope and assumptions

- The object of proof is the real-valued level 1 model at the binary64 values
  returned by `--inspect`. Use `.tran init=given`, grounded positive linear
  storage at every free node, positive resistors, grounded ideal voltage
  sources and independent current sources. MOS gates are insulated. Body
  effect and channel modulation are allowed. Gate capacitance, coupling,
  intrinsic charge, junction currents and BSIM are outside this proof.
  Use explicit instances. Synchronized `.parallel` scaling erases independent
  states before inspection and must be expanded.
- A DC clamp stays fixed. PULSE and PWL clamps or current sources may take
  **any history within their level range**, including arbitrary relative
  switching times. Widen a clamp range with `--input node=lo:hi`. Widen
  an initial voltage range with `--initial node=lo:hi`. Intervals must contain
  the inspected values. A prior history matters through its initial voltages.
- `--cap-tol` and `--kp-tol` are independent fractional half-ranges about
  nominal values. `--vto-tol` is an independent absolute error in volts.
  Parameters are constant in time. These switches take decimal numbers or
  fractions in base units. Repeat `--set NAME=VALUE` for Mirch deck overrides.
- Rational arithmetic controls signs. The sorted potential rounds each
  update down to a multiple of 2⁻¹⁹² V. Quantized graph weights and numerical
  searches only select candidates. Final checks use the physical inequalities
  again. Numerical traces can differ near a guard through solver error.

## Why sorting protects against arbitrary hidden histories

Negate voltages and currents for an upper guard. In these coordinates write
y for the protected node voltage, with capacitance C, and zᵢ for other
stored voltages, with capacitances cᵢ. A resistor or level 1 channel always
transfers charge from higher to lower voltage. Its instantaneous strength
can depend on the entire state. At equal voltages it transfers nothing.

Consider a hypothetical operation that connects one fresh hidden store
until complete equalization. It replaces v by αᵢ v + (1 − αᵢ) zᵢ where
αᵢ = C/(C+cᵢ). Define U as the smallest result starting from y over
ordered subsets using each hidden store at most once. Allow the empty
sequence, so U ≤ y. Swapping two consecutive stores changes the result
before later operations by (1−αᵢ)(1−αⱼ)(zⱼ−zᵢ). Thus put warmer stores
first, skipping stores at or above y. Every colder store helps in this order.

The key step is to **recompute this potential on the actual evolving
voltages**. On any piece with fixed order, its derivatives divided by
the corresponding capacitances are

- zero for ignored stores,
- the product of all α divided by C for y,
- the product of α from i through the coldest store divided by C for zᵢ.

These weights increase toward lower voltages. Each actual passive current I
therefore contributes I times a nonnegative weight difference to dU/dt.
At ties the joining pieces are continuous and tied-terminal currents vanish.
This proves the same bound for repeated, simultaneous and feedback-controlled
switching. The equalization sequence only evaluates U. Actual switches need
never follow it. U increases with each initial voltage and C, and decreases
with each hidden capacitance. One adversarial corner suffices.

For y initially 1 V and all hidden stores at zero this reduces to the
product of all α. The [two-store test](../../tests/charge/star.cir)
approaches 0.25 V by connecting one fresh load after another. Simultaneous
connection would predict 1/3 V and miss a 0.3 V failure.

## Charge leaving the region

Clip the potential's inputs at a common voltage H. Above H the weight is
zero. Incoming flow helps, and a rail at or above H cannot drain a node
below H. Other outward currents contribute at worst −I/C. Bound each
using the largest possible channel overdrive and voltage difference.
The channel expression increases in both arguments. Reverse body bias
only reduces the overdrive. In forward bias the continuation can add at
most γ√φ. For current-source drive, enlarge the voltage range by the
worst possible current divided by minimum local capacitance times the
horizon. At a global voltage extremum the passive terms point inward.

Subtract total possible lost charge divided by minimum C from the initial
potential. [A graph cut](regions.py) chooses between paying for hidden
capacitance and paying for the currents on outgoing edges. Charging each
hidden node as the first cold store overestimates its marginal effect and
makes the search additive. We also test the full reachable region and the
probe alone. Optimality of this search is unnecessary for validity.
The [weak interface](../../tests/charge/weak.cir) certifies 0.89909 V
through 1 ns by cutting at the 1 MΩ resistor and allowing 1 µA loss.

### Series paths

For a path starting at y, freeze each instantaneous nonnegative internal
conductance on the actual trajectory. Compare against a second path with
those same conductances, insulated ends and initial voltages set to the
running minimum of H and the initial lower bounds. Their descending
order persists. When adjacent values coincide, the higher-side neighbor
can only push up and the lower-side neighbor can only pull down. The
first reference voltage thus stays above the conserved weighted mean.
Minimize that mean over capacitor intervals by trying every split between
small capacitances on the high side and large ones on the low side.

The sum of positive reference-minus-actual charge deficits cannot grow
through an internal link. It can grow through outward currents only at
deficient nodes, whose actual voltage is below H. The same lost-charge
correction therefore applies. With n identical cold stores in series,
this improves 2⁻ⁿ to 1/(n+1) for an initial 1 V.

### Witnesses and feedback

[The witness search](witness.py) first checks initial violations. On DC
and PWL clamps or the first PULSE rise and hold, it can also prove that
a nominal trajectory crosses the guard. If each device current vanishes
on a flat prefix ending at t₀, the state is still initial there. Otherwise
use t₀ = 0. Suppose y stays at least g through T. For a candidate neighbor
z, let S = C(y₀−g). Bounding total incoming current to the pair by P gives
z ≤ z₀ + (S + P(T−t₀))/c throughout that interval. When this is below g,
z cannot supply y. Use that bound to get a minimum transfer J from y to
z during [a,T]. If J(T−a) exceeds S plus all possible incoming charge to y
from elsewhere, the guard is impossible. The excess is `margin_C`.
Failure to find such an interval establishes nothing about a violation.

With `--box`, [a second checker](invariant.py) searches for a rectangular
invariant enclosing every allowed initial voltage. At both faces of every
storage coordinate it verifies that minimum inward current is at least
maximum outward current for every other voltage and process corner.
The level 1 equations are locally Lipschitz on this box. Inward or tangent
flow at every face keeps the solution inside. Positive capacitances cannot
reverse those signs. This proof handles feedback without assuming that
the guessed box or any simulated operating point was correct.

See [the shared SRAM column](../../bench/charge/README.md) for replication,
a failed read and measured costs.
