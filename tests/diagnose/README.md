# Find a bias problem in an unfamiliar circuit

Use `inspect` to follow a node through the elaborated design before or
after a solve. A component port resolves to the same node as its external
connection, including ground.

```sh
make -s out/mirch
out/mirch inspect examples/mi/two_branches.mi left.output
out/mirch inspect examples/mi/two_branches.mi left.ref
python3 tests/diagnose/check.py out/mirch
```

The first query points to `a` and names `left.store` as the capacitor
fixing its initial voltage. To understand the DC case, try a capacitor
behind a bias resistor.

```sh
printf 'Vdd rail 0 1\nRbias rail n 10k\nCload n 0 2n\n.op\n' | out/mirch inspect - n
```

The displayed path `n -- Rbias -- rail -- Vdd -- 0` uses the fewest
explicit resistors, independent voltage sources and inductor shorts.
When voltages and currents are specified at startup, capacitor constraints
replace inductor shorts in this search. A transistor can still provide a
return when no such path exists. Inspect the listed pin connections and
model to see how it is driven. A path alone cannot guarantee solvability.

## Read a failure

```sh
printf 'Vbus rail 0 2\nVshift rail sense 1\nVprobe sense 0 3\n.op\n' | out/mirch run -
```

The error traces `sense` to ground. The drop through `Vshift` is −1 V
because it is traversed backwards. Add the 2 V drop across `Vbus` and
the circuit imposes 1 V, in conflict with the 3 V probe. Changing the
probe to 1 V still leaves a loop whose current is undetermined.
To measure the voltage without driving it, remove `Vprobe` and use
`.measure reading v(sense)`.

* **No DC return** identifies a group whose external current is prescribed.
  A nonzero net injection violates current balance. Equal and opposite
  sources can balance yet leave a voltage undefined.
* **Failed pivot** names an unknown at a particular solve. A flat current
  balance and the drive on a cutoff transistor describe that iterate.
  Check bias and scaling before drawing conclusions about the wiring.
* **Largest residual** gives the current or voltage error and its ratio
  to the solver limit. A small voltage difference across a very low
  resistance can vanish at the precision available to the solver.

Diagnostics do not insert a return resistor or relax convergence tests.
Use the JSON error code for automation. Messages may evolve as Mirch
learns to identify additional causes.

## Which Newton test failed?

These two deliberately difficult circuits show how to interpret the
machine-readable details. Both commands exit nonzero.

```sh
out/mirch --generic tests/diagnose/last_update.cir
out/mirch --generic --record --stream --reuse <<'CASES'
original tests/diagnose/shared_rail.cir
high - Vrail.dc=1e6
low - Vrail.dc=1
CASES
```

The [first circuit](last_update.cir) drives an unloaded gate through
5 × 10²¹ Ω. Its target is 500 V. The MOS step limiter allows 2 V per
iteration. After 99 steps the gate still needs about 302 V, while the
largest normalized residual is at `sense` and uses only 0.302 of its
allowance. The solver rejects the update. Looking at the residual alone
would miss the failure.

The [second circuit](shared_rail.cir) now reaches the original 500 V
target by ramping all supplies. To test the same diagnostic, raise the rail
to 1 MV, beyond the step budget. A temporary 1 mS path to ground changes
the divider target from 500 kV to 333⅓ kV. The last full check at
198 V finds a gate imbalance of −999.406 A and a correction of 333.135 kV.
Read `last_unshunted` to see the earlier failure on the physical network.
The next request sets the rail to 1 V and returns the expected 0.5 V.
The [single-load version](shunt.cir) now reaches 500 V with a fallback
that ramps the input. The extra branch on the shared rail changes which
sources qualify as isolated inputs.

Use the top-level `solve` and `error.code` to classify a case. When a DC
Newton attempt or the check on the rounded initial bias fails, `error.dc`
adds the following fields.

* `phase` is `bias` for a static solve, `initialization` for specified
  initial conditions or `event_projection` when reimposing storage
  at a transient event. Event projections include `time` in seconds
  on both the final attempt and any `last_unshunted` attempt.
  `stage` is `direct`, `contact` (an alternate starting guess), `shunt`
  or `unshunted` (the original equations after a shunt).
  `shunt` gives the temporary diagonal coefficient in S for electrical
  nodes and W/K for thermal nodes. `iterations` counts Newton solves
  attempted in that stage. A failed shunt includes the most recent
  `last_unshunted` attempt with its own code and message.
* At the iteration limit, `failed_test` identifies `residual`, `update`
  or `both`. Linear solves check only the residual. Nonlinear solves
  give the paired `residual` and undamped `update` at the last full
  check, plus `endpoint_residual` after applying the final damped step.
  The ordinary message quotes that endpoint residual. A failed pivot
  can interrupt Newton before a complete check. For a linear solve
  failure, look for `pivot` (an unknown) or `equation` (a row) when
  the solver can name it.
* At stage `rounding`, Newton already converged but rounding the
  bias, specified initial state or switch event lost too much precision
  for [transient integration](../dc/README.md).
  `residual` gives the first failed equation at the rounded voltages.
  That check requires no more Newton solves.
* Each check gives the worst `ratio` (absolute value divided by limit),
  the associated `name`, signed `value`, positive `limit` and `unit`.
  Residual `kind` distinguishes `equation`, `drive` and `weak_return`.
  Update `kind` distinguishes `node`, `current`, diode `junction` and
  `slope` (an auxiliary voltage slope scaled by capacitance, in A).
  A zero residual without a worst row gives only `ratio`. A quantity
  outside the representable range is `null`.
