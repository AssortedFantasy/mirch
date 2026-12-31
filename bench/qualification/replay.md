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

## A boost converter that never switches

The automatic BDF choice added in `e420d7a` can cost time and even
fail after tightening a tolerance on an idle gate. Rewire the public
[buck](../../tests/consolidated/cases/buck.cir) as a low-side boost
converter and check whether the carrier reaches the command.

```sh
m=out/mirch-models
sed -e '/^\*/d' -e 's/vin 0 12/vin 0 5/' -e 's/vref 0 2.5/vref 0 2/' \
    -e 's/out fb 10k/out fb 50k/' -e 's/V=100/V=40/' -e 's/comp 0 5n/comp 0 10n/' \
    -e 's/gate sw V=/gate 0 V=/' -e 's/vin gate sw sw/sw gate 0 0/' \
    -e 's/D1 0 sw/D1 sw out/' -e 's/sw out 47u/vin sw 33u/' \
    -e 's/sw out 1k/vin sw 1k/' -e 's/out 0 10$/out 0 24/' \
    tests/consolidated/cases/buck.cir > out/boost.cir
"$m" run out/boost.cir --json --ask 'gate v(gate) min' --ask 'start i(L1) at=0'
"$m" run out/boost.cir --json tran.method=sdirk2 tran.rtol=1e-7
"$m" run out/boost.cir --json tran.rtol=1e-7
```

At DC the ideal inductor fixes the switch node at 5 V. For output
voltage V the diode supplies I = V (1/24 + 1/60000) A, including
the feedback divider. At 27 °C solve
`5 − V = 0.05 I + 0.025864926 log(1 + I/1e−9)`.
This predicts 4.49791875 V and a command of 40 (2 − V/6) = 50.014 V.
Even at the 5 V carrier peak the gate rounds to 10 V. The ideal model
with KP = 2 A/V² draws **23.1 kA** through the MOS channel. There is
no regulated 12 V output in this experiment.

The 0.2.0 build above gave 4.497918752 V over 500–600 µs in 12,600
BDF steps at defaults. SDIRK2 gave the same mean in 598 steps, as did
auto in 0.1.0. With only `tran.rtol=1e-7` changed, auto returned
`E_NEWTON` at 4.950000139 µs, just after the first carrier peak.

A different bias reverses the method choice on cost. Change KP to
20 µA/V² and the reference to 0.8 V. The gate now swings from 0 to
10 V. BDF and SDIRK2 averaged 4.57940962 and 4.57940868 V over
10–20 µs in 2,387 and 57,277 steps respectively.

```sh
sed 's/kp=2.0/kp=20u/;s/600u/20u/g;s/500u/10u/g' out/boost.cir > out/active.cir
for method in auto sdirk2; do
    "$m" run out/active.cir --json tran.method=$method Vref.dc=.8 \
        --ask 'min v(gate) min' --ask 'max v(gate) max'
done
```

One rejected experiment used a first BDF step proportional to √rtol
after pulse corners instead of rtol. This recovered the idle case, but
moved the original buck's default mean from 4.695983681 to 4.695779370 V.
With `tran.rtol=1e-8 tran.atol=1e-11` the unchanged BDF and trap gave
4.695985049 and 4.695982552 V. The larger restart increased disagreement
with refined BDF from 1.37 to 206 µV.
