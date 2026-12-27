# Sharing a case across commands

[InputSpec and BoundCase](../../src/frontend.hpp) select the same circuit as
`run`, `check`, `inspect` and `--stream`. New command handlers can consume
common options in any order with `input.option(argc,argv,i)`. Pass positional
arguments to `input.argument(arg)`. Check remaining options explicitly.
Construct a `BoundCase` once the input is complete.

- Resolve checked paths with `node`, `device` and `observation`. Use `key`
  when comparing many names. The native dialect folds ASCII case. Checked
  designs preserve case and resolve terminal aliases. Node indices exclude
  ground, which is −1. Indices expire on renumbering.
- Use `quantity` for tool arguments after binding. Checked input requires
  the expected physical dimension. Native input accepts deck scales.
- Validate supported analyses, call `require_primitive` if derived answers
  cannot be produced. For a single-output tool, `select_one` handles this
  check and optional probe selection. Then call `prepare_models` before solving. Loading a
  case never selects a solver or a fallback. Report the actual method used.
- For session reuse, add per-row options to a fresh copy of shared controls.
  Finish using the bound circuit before another load or discard. Use
  independent bindings without a session when two cases must coexist.

Run `make -s out/check-frontend && out/check-frontend` to check name resolution,
unit handling, overrides and failed replacements. The [session checks](../session/check.py)
cover stream handling and snapshot reuse across dialects.


## Two launches, one observation

The [checked circuit](launch.mi) averages two triangular pulses. Its
`Drive` and `drive` sources differ only by case. Move them together and
the peak remains 0.5 V. Giving only `Drive` a 1 ns delay lines up both
crests, reaching 1 V. The second command intentionally exits 1.

```sh
out/mirch skew tests/frontend/launch.mi --experiment overlap --observe peak --delay Drive,drive=0s:1ns --limit 600mV
out/mirch skew tests/frontend/launch.mi --experiment overlap --observe peak --delay Drive=0s:1ns --limit 600mV
printf '%s\n' Feed.n > out/launch.watch
out/mirch disturb 400mV --watch out/launch.watch tests/frontend/launch.mi --experiment overlap
```

For the original launches `Feed.n` and `feed.n` both connect to `out`,
which crosses 400 mV at 0.8 ns and returns at 2.2 ns. Watching both
aliases would count the same physical node twice, so the command
reports `E_WATCH`.
