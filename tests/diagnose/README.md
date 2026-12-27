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
