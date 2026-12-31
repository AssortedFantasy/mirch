# Python API

Use Python 3.10 or newer. From this checkout run `make -sj4` and
`export PYTHONPATH="$PWD/python${PYTHONPATH:+:$PYTHONPATH}"`. For the
packaged client and solver see [installation](../README.md#install).
Pass `mirch="out/mirch"` to `study` to select the local build explicitly.

## Check the answer before taking its value

```python
from mirch import study

with study("examples/filter.mi", experiment="charge", mirch="out/mirch") as base:
    for load in ("1nF", "3nF"):
        answer = base.edit("dut.c", load).ask()
        high = answer.row["results"]["high"]
        print(load, high["status"], answer.value("final", "V"))
        if high["status"] == "ok":
            print("90% crossing in seconds", answer.value("high", "s"))
```

The first capacitor reaches 90% in about 2.303 µs. The second reaches
only 0.811 V in 5 µs. Both solve. Only the first has a crossing.
`Answer.complete` covers all requested measurements. Check the individual
status if you need just one. `value` checks the requested unit.

## Choose an interface

| Import from `mirch` | Use it for |
|---|---|
| `study`, `Design`, `Answer` | [Open a frozen deck](stream.md#use-ordinary-python), derive edits and ask questions inside the context manager. Reopen to pick up a file change. |
| `CaseError`, `WorkerError` | A rejected or failed case carries `row`, `code` and `solve` on `CaseError`. A worker failure concerns the process or protocol. |
| `find_mirch` | Resolve the [executable](../python/mirch/_executable.py) before launching a study. |
| `Circuit` | [Construct a circuit](../examples/python/circuit.md) in Python. |
| `ask_many`, `ProcessCorners` | [Group requests](stream.md#ask-independent-questions-in-groups) or [change process corners](pdk.md#run-one-design-at-several-corners). |
| `Differentiable` | [Read Jacobians](stream.md#read-a-jacobian-from-python) or [connect an optimizer](../examples/python/differentiable.md). |
| `NativeSession`, `NativeError` | [Load the shared library](../lib/README.md) for in-process calls. Check waveform lifetimes before reusing the session. |

## Specialist modules

Import these directly, for example `from mirch.eye import Eye`.
Links on module names open their definitions and signatures.

| Module | Starting point |
|---|---|
| [`mirch.comparison`](../python/mirch/comparison.py) | `Comparison`, `Limit`, `Absent` for [design requirements](comparison.md) |
| [`mirch.feedback`](../python/mirch/feedback.py) | `PwlDrive` for a [sampled controller](feedback.md) |
| [`mirch.mismatch`](../python/mirch/mismatch.py) | `project` for [local variation](../bench/gradients/README.md#how-does-threshold-mismatch-move-an-answer) |
| [`mirch.transient_noise`](../python/mirch/transient_noise.py) | `BandNoise` for [seeded finite-band excitation](../bench/noise/transient.md) |
| [`mirch.spef`](../python/mirch/spef.py) | `read_spef` and `Spef.stitch` for [distributed wiring](spef.md) on post-0.2.0 builds |
| [`mirch.channel`](../python/mirch/channel.py) | `fit_touchstone` or `rlgc` for a [transient subcircuit](ports.md#drive-a-channel-in-transient) |
| [`mirch.line_fit`](../python/mirch/line_fit.py) | `fit_uniform_line` for a reciprocal two-port assumed to be a uniform line |
| [`mirch.coupled`](../python/mirch/coupled.py) | `coupled_rlgc` for a symmetric pair of lines |
| [`mirch.eye`](../python/mirch/eye.py) | `Eye` for [sampling a known bit pattern](stream.md#sample-a-bit-pattern) |

See [the package exports](../python/mirch/__init__.py) for the top-level
interface and [stream semantics](stream.md#line-protocol) for case isolation.
