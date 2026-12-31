# Replaying historical circuits against a release

Run the [opt-in suites](replay.py) against a [BSIM4 and OSDI build](../../docs/models.md)
and a trusted [ASAP7 all-corners kit](../../docs/pdk.md). The runner uses
the executable you supply and never builds or downloads dependencies.

```sh
python3 bench/qualification/replay.py out/mirch-models --jobs 5 \
    --asap7 out/process/asap7-corners --show
python3 bench/qualification/replay.py mirch --suite yotta --suite gate --show
```

An executable name uses PATH. Suites run in sequence. `--jobs` limits
concurrent cases within parallel replays. Without `--asap7`, the full run
skips contacts, five Exa cases, Quetta 11 and Ronna 06. Requesting contacts
explicitly without the kit is an error. Without `--show`, successful checks
are silent and skips stay visible. A failing suite gives a replay command
and the remaining suites still run. Check the final exit code.

## What passed on 0.2.0?

The first command passed all 17 suites on Linux x86-64 using the checks
from `7ae62a1` and a GCC 13.3 release executable with SHA-256
`60d8d3f3f7dcfe719d4d3914e67cf8436731bffbe29324c5bab0da83d9552840`.
The first eight suites cover 163 entries. Some reuse decks or change a
method. A checked refusal still leaves the original request unresolved.

| Suite | Entries | Observed outcome |
|---|---:|---|
| [Seams](../../tests/seams/README.md) | 17 | 16 numerical checks and one `E_SWITCH` with a separate gated control |
| [Exa](../../tests/exa/README.md) | 42 | 35 complete, one open input with unavailable resistance, six unresolved |
| [Quetta](../../tests/quetta/README.md) | 23 | 14 solutions, five fits, four refusals |
| [Ronna](../../tests/ronna/README.md) | 29 | 18 solutions, six fits, five refusals |
| [Yotta](../../tests/yotta/README.md) | 25 | Case 22 returned `E_HB_ORDER`. The other 24 commands succeeded, counting both methods on 03. |
| [Quecto](../../tests/quecto/README.md) | 8 | Seven solutions or fits and one `E_HB_ORDER` |
| [Consolidated](../../tests/consolidated/README.md) | 8 | Six solved and two `E_NEWTON` diagnostics |
| [Channels](../../tests/consolidated/channels/README.md) | 11 | All fitted. Worst absolute S error at withheld midpoints was 1.49 × 10⁻⁸. |

The other nine suites check compact charge, feedback, driven shooting,
RF, gate mixing, device reuse, execution plans, transient edges and
supply contacts. In [edges](../../tests/bdf/edges.py), both the OAI and
NOR stacks still returned `E_NEWTON`. The runs with explicit diffusion
geometry succeeded on changed circuits.

## Would the recovery diode measurement survive refinement?

[Yotta 22](../../tests/yotta/replay.py) compares the magnitude of a
10 MHz drive's fifth harmonic. The sine and cosine time origins differ
by a quarter cycle, so the same periodic solution predicts equal
magnitudes. Order 15 fails the complex coefficient check at order 17.
Raising the order to 127 gives 176.342728 mV. The 2 µs settled transient
with a 20 ps step gives 176.344563 mV. Repeating the transient control
with `.tran 10p 2u` and `.tran 5p 2u` moves the estimate by another
4.84 nV and 2.16 nV respectively. The final difference from order 127
is 1.842 µV. Both methods share the diode model. This comparison
checks numerical agreement for this observable only.
