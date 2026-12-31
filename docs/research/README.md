# Research index

Browse by [topic](../roadmap.md). These are optional experiments. Use the
specified inputs when reproducing a prediction and adapt the experiments to
answer new questions. Numerical predictions, published characterization values
and stretch targets have different roles. None is a measured Mirch result.
Treat every proposed speedup as a checkpoint. Ask what still stands between
that result and the [least possible work](../experiments.md#go-for-light-speed).

| Topic | Question | Example test |
|---|---|---|
| DIALECT | [Which netlist is harder to misread?](dialect.md) | Change one branch and preserve a partial measurement failure. |
| DIALECT | [What survives a change of experiment?](experiment-language.md) | Change stored charge on a floating node. |
| CELL | [Can we reproduce a published cell delay?](pdk.md) | Resolve one SKY130 inverter, including body pins, geometry and slew. |
| CASES | [When can we skip inactive transistors?](activity.md) | Exercise every output bit with four isolated edges. |
| CASES | [What does a sparse write disturb?](sram.md) | Check four cells, including a neighbor sharing the wordline. |
| CASES | [What does digital timing miss?](analog.md) | Resolve a 15 nV excursion beyond a settling band. |
| CASES | [What can be eliminated after extraction?](extraction.md) | Catch coupling that equal inputs conceal. |
| CASES | [Can a converter skip cycles?](power.md) | Compare ripple at switching edges with the actual extrema. |
| CASES | [Can we trust a periodic solution?](periodic.md) | Resolve slow decay and the complex voltage of a mixer spur. |
| CASES | [Can a channel fit preserve the first reflection?](integrity.md) | Reverse the load mismatch and verify both voltage and current. |
| CASES | [Can one calculation cover infinitely many input histories?](histories.md) | Bound a line's worst overshoot. Break the worst pattern with a clamp. |
| SOLVE | [Which operating point did we find?](convergence.md) | Separate a mathematical root from the state's stability. |
| TRACE | [How much of a factorization changed?](sparse.md) | Move one shunt and compare affected pivots. |
| SCALE | [When do local steps repay synchronization?](multirate.md) | Change coupling and check exchanged charge. |
| CELL | [When is reusing setup worthwhile?](sweeps.md) | Time sizing and rewiring through the same external script. |
| SCALE | [Can gradients accelerate sizing?](gradients.md) | Perturb two time constants independently before scaling to 80 widths. |

Use the [experiment contract](../experiments.md). For a new result, link a
short report from its question. Include the hypothesis, exact revision,
command, inputs, reference, error and runtime, decision and smallest failing
case. Preserve unsuccessful attempts and name the condition for revisiting them.
