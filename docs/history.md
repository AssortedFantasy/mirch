# Replaying an experiment

Old measurements are useful when they tell you **which mistake to look
for**. You can challenge the following results from a source archive with
the default build. Run from the repository root.

```sh
make -sj2
python3 tests/differential/check.py out/mirch
python3 tests/differential/replay.py out/mirch
python3 -m tools.fuzz --mirch out/mirch
python3 bench/verify/sharing.py out/mirch --report out/sharing.json
```

The first three checks are silent on success. The last prints the current
and trip time for each startup.

* **When can three refinements agree on the wrong design?** In the
  [400 V monitor](../tests/differential/README.md), the added steps came
  after the decision. Even identical fresh and reused answers picked the
  wrong resistor. Mirch now checks voltage differences at their own scale.
  The tests compare both ways of running the circuit to an independent
  RC solution. Only 1 kΩ passes the early 24 µV limit.
* **Should a disconnected divider break a DC solve?** Adding a 500 V
  island once made a separate diode circuit fail to converge. The
  [minimized decks and controls](../tools/fuzz/README.md) retain the
  original failures and expected answers. Try a new reference voltage
  and check the diode load line again.
* **Does a successful DC solve predict startup?** In the
  [parallel diodes](../bench/verify/sharing.md), the nearly equal DC
  split hides an instability. With ballast, the first 350 mA crossing
  comes after 35 ms. A 12 ms run correctly finds none. This challenges
  the choice of analysis and observation window even with a working solver.

## Which version ran?

Short Mirch revision IDs in older tables identify the source measured
during development. Some belong to branches outside the published history.
A source snapshot can omit the entire earlier history. In a Git checkout,
`git rev-parse --verify 'REV^{commit}'` with the cited ID in place of
`REV` checks local availability. A shallow checkout can also lack a
published commit. IDs for external models refer to their own repositories.
Use `sha256sum` on the executable to check a reported binary digest.

* The [mesh corner replay](../lab/corner/README.md#cost-of-this-proof)
  reconstructs the earlier full sum from a small patch. Check both source
  digests before timing. That recovers these two files byte for byte.
  Your compiler, CPU and timings can still differ.
* The [sparse ordering comparison](../tests/linear/README.md#the-perimeter-trap)
  changes one ordering decision in today's solver. It can test whether
  the old failure mechanism survives. The original builds and times in
  the [solver tables](../bench/linear/README.md) are historical.
* The two separate evaluations in the [integration report](integration.md)
  have no public inputs or raw results here. Their counts cannot serve as
  acceptance tests. The linked public circuits exercise related questions.

## Leave the next experiment reproducible

Preserve the smallest useful input, independent prediction, exact command
and observed failure, even when you abandon the idea. Record the measured
revision, any local changes and the public replay separately. If the old
build is unavailable, mark the gap and give a current test with its limits.
For [new measurements](experiments.md), keep the old result alongside
the new one. Explain any change to the workload or error budget.
