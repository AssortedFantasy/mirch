# Where should four CPUs go during an SRAM sweep?

One four-CPU solver delivered the first answer fastest. Four independent
one-CPU solvers finished the sweep fastest and used less total CPU time.
Two simultaneous solvers gave an intermediate choice. These observations
apply to four independent edits on the [connected SKY130 arrays](CONNECTED.md).

| Array | Jobs × CPUs/job | First ms | All four ms [range] | Writes/s | Solver CPU s | Host CPU s |
|---|---:|---:|---:|---:|---:|---:|
| 8 × 4 | 1 × 4 | 168 | 540 [523–562] | 7.41 | 1.855 | 0.020 |
| 8 × 4 | 2 × 2 | 200 | 390 [386–413] | 10.26 | 1.417 | 0.019 |
| 8 × 4 | 4 × 1 | 313 | 324 [324–327] | 12.35 | 1.216 | 0.021 |
| 16 × 12 | 1 × 4 | 850 | 3319 [3277–3328] | 1.21 | 8.761 | 0.029 |
| 16 × 12 | 2 × 2 | 1211 | 2548 [2417–2705] | 1.57 | 8.050 | 0.030 |
| 16 × 12 | 4 × 1 | 1910 | 2008 [2004–2010] | 1.99 | 7.783 | 0.029 |

Each row gives medians of three trials on shared Linux x86-64 hardware.
The CPU columns sum user and system time separately for all simulator
threads and the Python host. First means the earliest fully checked answer
inside any worker. Waiting specifically for the 1 fF result preserves the
ordering. For one, two and four jobs the medians were 168, 204 and 323 ms
on the smaller array and 850, 1,233 and 2,006 ms on the larger one.

Throughput counts all four answers and includes teardown. The number of
available CPUs per process limits the
[BSIM4 workers](../../models/bsim4/workers.md). Actual parallelism can
vary as the solver runs.

[The script](concurrency.py) reloads the pinned PDK and generates one
shared deck inside every timer. It starts one [Python study](../../docs/stream.md#use-ordinary-python)
per disjoint CPU subset. Each study owns a solver process, gets loads
round-robin and reuses its frozen circuit. The four values of
`Cfa_0_0.c` are 1, 3, 5 and 7 fF on the selected cell's rising storage node.
The process counts rotate through three orders. Python startup, imports
and control runs are outside the timer.

Every measurement matched a fresh Mirch process with the capacitor
written directly into its deck. There were 135 probes per write on the
8 × 4 array and 775 on the 16 × 12 array. Delay moved from 56.47 to
73.65 ps and 57.23 to 74.40 ps respectively. Against separately refined
ngspice 47 KLU traces, the worst differences across both arrays were
0.0088 ps, 25 µV and 0.0142 fC. We used the
[connected checks and budgets](CONNECTED.md#what-the-checker-measures),
including the edge counts in ngspice. Mirch used a 25 ps cap, rtol 0.01
and atol 0.0005. An earlier 18/19 Ω bit-line driver pair triggered a
dynamic gmin warning in ngspice on the larger array. The capacitive sweep
keeps the DC problem fixed.

## Replay

Use the [public cache and BSIM4 build](CONNECTED.md#try-a-circuit).
Choose four available Linux logical CPUs on different physical cores.
The JSON includes executable and deck hashes, control values, reference
drift, raw CPU times and the completion time for each edit.

```sh
taskset -c 0-3 python3 bench/pdk/concurrency.py "$cache" \
    --mirch out/mirch-models --ngspice "$NGSPICE" --repeat 3 \
    --report "$cache/concurrency.json"
```

Changing the number of studies also changes startup and reuse costs.
A single adaptive search may need the first answer before choosing a
second load. Independent jobs may need more memory or contend for other
resources. Repeat the experiment for the intended workload and CPU set.
