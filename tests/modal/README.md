# Coupled RC without a time grid

From the project root run `python3 tests/modal/check.py out/mirch`.
Successful modal solves must use zero transient steps.

* The [two-mode victim pulse](../../docs/research/extraction.md) lasts a few
  microseconds inside a 1,000-second measurement window. The receiver returns
  to zero. Check both 100 mV crossings, the 125 mV peak, the clipped peak,
  voltage difference and the 500 pC returned through the quiet supply.
* A hand-eliminated three-state system integrated at two RK4 resolutions
  checks two DC rails of opposite orientation, nonzero capacitor initial
  voltages, circulating currents and displacement current into both rails.
* Sixteen unequal grounded RC branches coupled by capacitors are evaluated
  by a Taylor series through order 24. The tiny tail of a localized mode
  broke an initial eigenvector residual check. The check now includes a
  roundoff term proportional to the mode's largest component.
* A decimal loop sets two nodes to 0.2 and 0.3 V and their difference
  to −0.1 V. The modal and [memory](../../bench/sram/guard.py) paths
  allow half a binary64 epsilon times the sum of the three magnitudes
  when checking redundant ICs. Changing that difference by 0.1 nV must
  still yield `E_IC`, even below the default transient tolerance.

`modal-rc` handles `init=given` with DC sources, grounded voltage rails and
positive resistors and capacitors. Voltage differences on the capacitors
must determine every free node consistently. Both grounded matrices must
pass Cholesky factorization. A cyclic Jacobi eigensolver computes all
decay modes in capacitor-normalized coordinates. Each requested probe is
a constant plus a sum of exponentials. Currents through voltage sources
include both conductance and displacement terms. Crossing detection uses
[recursive isolation of turning points](../../src/modes.cpp).

Dense work grows cubically, so general meshes are limited to 64 free nodes
and 128 nodes in all. Unsupported topologies, failed numerical checks and
an exhausted search budget fall back to the adaptive method. A threshold
within the modal roundoff guard of an extremum yields `uncertain_crossing`.
At an asymptotic threshold the solver removes the slowest exponential
before testing signs, avoiding a false crossing in a rounded tail. These numerical checks do not certify a bound on
forward error. Near cancellation can obscure a signal many orders of
magnitude smaller than the drive. Use `--generic` for a separate integration
and refine the tolerances when the distinction matters.

## A long open ladder

Dense setup loses to adaptive stepping on some networks with tens of nodes.
The `ladder-rc` path instead recognizes a single grounded voltage source,
equal series resistors in one unbranched path, and identical uncharged
grounded capacitors after each resistor. The source and all passives can
be reversed in the input. One edited capacitance invalidates this path.

At section i of n, the unit-step deficit is a sum over k from 0 through n−1.
For θ = (2k+1)π/(2n+1), the weight is
2 sin(iθ) cot(θ/2)/(2n+1) and the decay rate is 4 sin²(θ/2)/(RC).
These sine functions vanish at the fixed input and have equal values
at the far-end section and its fictitious neighbor, enforcing zero load
current. Every individual section responds monotonically because the
state matrix has nonnegative off-diagonal entries. This allows bisection
for a single-ended threshold. An edge or extremum between two distinct
dynamic taps still needs the general solver.

The graph scan is linear. Pole generation stops once the exponential rounds
to zero, since all subsequent decay rates are larger. Early samples and
integrals starting at zero can require all n modes per query. An explicit
netlist still incurs linear input and memory cost. Try a large case with

```sh
python3 tests/modal/scale.py out/mirch 1000000
```

The script reports wall time from deck generation through JSON consumption
and peak child RSS in KiB on Linux. A million sections require about 1 GiB.
Outside that timer, an independent inverse Laplace transform checks both
the far-end voltage at n²RC and the returned half-rise time to 10 nV in
voltage. The total charge at 1000 n²RC should agree with nC times the
drive to relative error 1e−10. The slowest rate is at least
1/((n+1/2)² RC), so the symmetric system's remaining voltage deficit
has negligible norm there. The smaller 65-section case also runs in the
[Poisson sum test](../check.py) with an altered-load control.
